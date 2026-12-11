#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/ds/string/PolyHash61.hpp"
#include "neo/base/ds/string/RollingHash.hpp"
// 永続文字列 PersistentString。連結、部分文字列、挿入、削除、両端の追加と削除、先頭の切り捨てを O(log n) で行い、
// コピーと代入は版を共有するので O(1)。一致と大小は法 2^61 - 1 の多項式ハッシュで決める (確率的)。
// 中身は、文字を 32 個ほど詰めた葉を持つ重み平衡の木 (葉の数で釣り合いを取る) で、節に前向きと後ろ向きのハッシュを持つ。
// 木とハッシュは persistent_string_internal に隠し、使う側には std::string に似た口だけを見せる。
// - 葉は 2D 個まで入り、隣り合う 2 枚の葉の長さの和は 2D 以上になる (葉が 1 枚だけの木は縛らない)。D は 32 で、葉の容量は 64。
//   葉には 8 文字ごとのハッシュの表を持ち、葉の一部の積を要素を畳まずに作る。
// - 永続は常に有効で、どの操作も道の上の節と葉を写して新しい根を作る。使わなくなった版の節と葉は、使う側が
//   gc(生かす版の列) を呼んで置き場の前へ詰める。pool_empty() は gc を呼ぶとよい頃かを返す。
// - 比べる口は、全体のハッシュを比べて一致を O(1) で見て、食い違うときは 2 本の木を同時に降りて最初の食い違いを探す。
//   1 回の比べで誤る確率は、長さを L として L / 2^61 ほど。
namespace persistent_string_internal {
// 葉の一部の積のための基数の冪 (0..1024)。基数はプロセスごとの乱択なので、初めて使うときに 1 回だけ作る。
// 1024 より長い冪は 2 乗で作る (葉の容量は 64 なので、ふつうは 1024 に届かない)。
inline std::uint64_t leaf_pow(int k) {
 static const std::array<std::uint64_t, 1025> t= [] {
  std::array<std::uint64_t, 1025> a{};
  a[0]= 1;
  const std::uint64_t B= RollingHash::base();
  for(int i= 0; i < 1024; ++i) a[i + 1]= monoid::PolyHash61::mul(a[i], B);
  return a;
 }();
 if(k <= 1024) return t[k];
 std::uint64_t r= 1, b= RollingHash::base();
 for(int e= k; e; e>>= 1, b= monoid::PolyHash61::mul(b, b))
  if(e & 1) r= monoid::PolyHash61::mul(r, b);
 return r;
}
// 葉に文字を詰める列の木に載せるハッシュ。値は monoid::PolyHash61::T (前向き、後ろ向き、基数の長さ乗) で、
// 基数は monoid::PolyHash61 と同じく RollingHash::base() を共有する。
struct Hash61Char {
 using T= monoid::PolyHash61::T;
 [[gnu::always_inline]] static T ti() { return monoid::PolyHash61::ti(); }
 [[gnu::always_inline]] static T op(T a, T b) { return monoid::PolyHash61::op(a, b); }
 [[gnu::always_inline]] static T from_char(char c) { return monoid::PolyHash61::from_char(c); }
 // 要素の並び p[0, n) の積。h は前から、hr は後ろから (hr = sum p_i B^i)、p は B^n。
 static T from_range(const char* p, int n) {
  const std::uint64_t B= RollingHash::base();
  std::uint64_t h= 0, hr= 0, pw= 1;
  for(int i= 0; i < n; ++i) {
   const std::uint64_t c= std::uint64_t((unsigned char)p[i]);
   h= monoid::PolyHash61::add(monoid::PolyHash61::mul(h, B), c);
   hr= monoid::PolyHash61::add(hr, monoid::PolyHash61::mul(c, pw));
   pw= monoid::PolyHash61::mul(pw, B);
  }
  return {h, hr, pw};
 }
 // 葉の表。K 個ごとに、先頭からのハッシュ hf と、末尾から読んだハッシュ hb を持つ。
 // 葉の [l, r) の積は、h(l, r) = hf(r) - hf(l) B^(r-l)、hr(l, r) = hb(n-l) - hb(n-r) B^(r-l) で作る。
 // hf と hb を区切りから端数だけ畳んでから引き算するので、葉の一部の積が O(K) で済み、葉を大きくしても比べる口が遅くならない。
 static constexpr int LEAF_K= 8;
 template <int CAP> struct LeafAux {
  std::uint64_t hf[CAP / LEAF_K + 1];  // hf[j] = s[0, jK) のハッシュ
  std::uint64_t hb[CAP / LEAF_K + 1];  // hb[j] = 末尾 jK 文字を逆から読んだハッシュ
 };
 // x までの先頭からのハッシュ h(0, x)。
 [[gnu::always_inline]] static std::uint64_t hf_at(const char* p, const std::uint64_t* hf, int x, std::uint64_t B) {
  const int j= x / LEAF_K;
  std::uint64_t h= hf[j];
  for(int i= j * LEAF_K; i < x; ++i) h= monoid::PolyHash61::add(monoid::PolyHash61::mul(h, B), std::uint64_t((unsigned char)p[i]));
  return h;
 }
 // 末尾 t 文字を逆から読んだハッシュ hb(t)。
 [[gnu::always_inline]] static std::uint64_t hb_at(const char* p, const std::uint64_t* hb, int n, int t, std::uint64_t B) {
  const int j= t / LEAF_K;
  std::uint64_t h= hb[j];
  for(int q= j * LEAF_K; q < t; ++q) h= monoid::PolyHash61::add(monoid::PolyHash61::mul(h, B), std::uint64_t((unsigned char)p[n - 1 - q]));
  return h;
 }
 // 葉の表と積を作る。hf と hb の 2 つの列を 1 つのループで交互に伸ばす (依存の鎖を 2 本にして、掛け算を待たせない)。
 template <int CAP> static T build_leaf(const char* p, int n, LeafAux<CAP>& a) {
  const std::uint64_t B= RollingHash::base();
  std::uint64_t hf= 0, hb= 0;
  int j= 0;
  for(int i= 0; i < n; ++i) {
   if((i & (LEAF_K - 1)) == 0) a.hf[j]= hf, a.hb[j]= hb, ++j;
   hf= monoid::PolyHash61::add(monoid::PolyHash61::mul(hf, B), std::uint64_t((unsigned char)p[i]));
   hb= monoid::PolyHash61::add(monoid::PolyHash61::mul(hb, B), std::uint64_t((unsigned char)p[n - 1 - i]));
  }
  if(n % LEAF_K == 0) a.hf[j]= hf, a.hb[j]= hb;
  return {hf, hb, leaf_pow(n)};
 }
 // 葉の先頭 k 個の表 (先頭からの表は親から写し、末尾からの表だけ畳む) と、末尾からの積。
 template <int CAP> static std::uint64_t build_left(const char* p, const LeafAux<CAP>& a, int k, LeafAux<CAP>& out) {
  const std::uint64_t B= RollingHash::base();
  const int jl= k / LEAF_K;
  for(int j= 0; j <= jl; ++j) out.hf[j]= a.hf[j];
  std::uint64_t hb= 0;
  int j= 0;
  for(int i= 0; i < k; ++i) {
   if((i & (LEAF_K - 1)) == 0) out.hb[j]= hb, ++j;
   hb= monoid::PolyHash61::add(monoid::PolyHash61::mul(hb, B), std::uint64_t((unsigned char)p[k - 1 - i]));
  }
  if(k % LEAF_K == 0) out.hb[j]= hb;
  return hb;
 }
 // 葉を先頭 k 個と残りに割った 2 つの葉の表と積。左の先頭からの表と右の末尾からの表は親から写し、
 // 左の末尾からの表と右の先頭からの表だけ畳む (build_leaf を 2 回呼ぶと掛け算が 2 倍になる)。
 template <int CAP> static std::pair<T, T> split_leaf(const char* p, int n, const LeafAux<CAP>& a, int k, LeafAux<CAP>& al, LeafAux<CAP>& ar) {
  const std::uint64_t B= RollingHash::base();
  const std::uint64_t hbl= build_left(p, a, k, al);
  const int m= n - k;
  const int jr= m / LEAF_K;
  for(int j= 0; j <= jr; ++j) ar.hb[j]= a.hb[j];
  std::uint64_t hf= 0;
  int j= 0;
  for(int i= 0; i < m; ++i) {
   if((i & (LEAF_K - 1)) == 0) ar.hf[j]= hf, ++j;
   hf= monoid::PolyHash61::add(monoid::PolyHash61::mul(hf, B), std::uint64_t((unsigned char)p[k + i]));
  }
  if(m % LEAF_K == 0) ar.hf[j]= hf;
  return {{hf_at(p, a.hf, k, B), hbl, leaf_pow(k)}, {hf, hb_at(p, a.hb, n, m, B), leaf_pow(m)}};
 }
 // 葉の先頭 k 個だけの表と積 (truncate 用。n は split_leaf と形をそろえるためで、使わない)。右の半分を作らない。
 template <int CAP> static T take_leaf(const char* p, int, const LeafAux<CAP>& a, int k, LeafAux<CAP>& out) {
  const std::uint64_t hb= build_left(p, a, k, out);
  return {hf_at(p, a.hf, k, RollingHash::base()), hb, leaf_pow(k)};
 }
 // 葉 pa (長さ la) と葉 pb (長さ lb) をつないだ葉の表と積を作る。区切りごとに掛け算 1 回で済む。
 template <int CAP> static T glue_leaf(const char* pa, int la, const LeafAux<CAP>& aa, const char* pb, int lb, const LeafAux<CAP>& ab, LeafAux<CAP>& out) {
  const std::uint64_t B= RollingHash::base();
  const int lc= la + lb;
  const std::uint64_t ha= hf_at(pa, aa.hf, la, B), hb2= hf_at(pb, ab.hf, lb, B);
  const std::uint64_t ra= hb_at(pa, aa.hb, la, la, B), rb= hb_at(pb, ab.hb, lb, lb, B);
  for(int j= 0; j * LEAF_K <= lc; ++j) {
   const int x= j * LEAF_K;
   out.hf[j]= x <= la ? hf_at(pa, aa.hf, x, B) : monoid::PolyHash61::add(monoid::PolyHash61::mul(ha, leaf_pow(x - la)), hf_at(pb, ab.hf, x - la, B));
   out.hb[j]= x <= lb ? hb_at(pb, ab.hb, lb, x, B) : monoid::PolyHash61::add(monoid::PolyHash61::mul(rb, leaf_pow(x - lb)), hb_at(pa, aa.hb, la, x - lb, B));
  }
  return {monoid::PolyHash61::add(monoid::PolyHash61::mul(ha, leaf_pow(lb)), hb2), monoid::PolyHash61::add(monoid::PolyHash61::mul(rb, leaf_pow(la)), ra), leaf_pow(lc)};
 }
 // 葉の [l, r) の積。p は先頭、n は葉の長さ。
 template <int CAP> static T leaf_prod(const char* p, const LeafAux<CAP>& a, int n, int l, int r) {
  const std::uint64_t B= RollingHash::base(), pw= leaf_pow(r - l);
  const std::uint64_t h1= hf_at(p, a.hf, l, B), h2= hf_at(p, a.hf, r, B);
  const std::uint64_t b1= hb_at(p, a.hb, n, n - l, B), b2= hb_at(p, a.hb, n, n - r, B);
  return {monoid::PolyHash61::sub(h2, monoid::PolyHash61::mul(h1, pw)), monoid::PolyHash61::sub(b1, monoid::PolyHash61::mul(b2, pw)), pw};
 }
};
// 文字を葉に詰めた重み平衡の木。常に永続で、節と葉は作るだけで、使い回さない。
// 節は左右の子、部分木の要素数、部分木の葉の数、両端の葉の長さ、隣り合う 2 枚の葉が短いかの 2 bit、ハッシュを持つ。
// 葉は文字の列、長さ、ハッシュの表、ハッシュを持つ。
struct StringTree {
 static constexpr int DD= 32;      // 葉の長さの目安 (隣り合う 2 枚の葉の和の下限は 2DD)
 static constexpr int CAP= 2 * DD;  // 葉の容量
 using L8= unsigned char;
 using T= Hash61Char::T;
 using Aux= Hash61Char::LeafAux<CAP>;
 struct Node {
  int ch[2];      // 正なら内側の節、負なら葉 (葉は -ch 番)
  unsigned sz;    // 部分木の要素数
  unsigned lc;    // 部分木の葉の数 (釣り合いの重み)
  L8 fr, bk;      // 部分木の左端と右端の葉の長さ
  unsigned char bad;  // 1: 先頭の 2 枚の葉の和が 2D 未満、2: 末尾の 2 枚の和が 2D 未満 (葉は 0)
  T sum;          // 部分木の積
  Node() {}       // 作るたびに要る欄を書くので、0 埋めをしない
 };
 struct Leaf {
  char a[CAP];    // 要素
  L8 len;         // 入っている要素数
  Aux aux;        // ハッシュの表
  T sum;          // 葉の積
  Leaf() {}       // 作るたびに要る欄を書くので、0 埋めをしない
 };
 template <class U> using Vec= std::vector<U, alloc_internal::Alloc<U>>;
 static inline Vec<Node> nd= Vec<Node>(1);  // 0 は空の木
 static inline Vec<Leaf> lf= Vec<Leaf>(1);
 // 置き場の量を 16 byte を 1 として数える。葉は要素の配列を持つので、大きさの比で数える。
 static constexpr std::size_t NODE_UNITS= (sizeof(Node) + 15) / 16, LEAF_UNITS= (sizeof(Leaf) + 15) / 16;
 static inline std::size_t gc_at= std::size_t(1) << 22;
 [[gnu::always_inline]] static bool same_value(const T& a, const T& b) { return a.h == b.h && a.p == b.p; }
 [[gnu::always_inline]] static unsigned isz(int i) { return i > 0 ? nd[i].sz : i < 0 ? lf[-i].len : 0; }
 [[gnu::always_inline]] static unsigned ilc(int i) { return i > 0 ? nd[i].lc : (i < 0 ? 1u : 0u); }
 [[gnu::always_inline]] static T isum(int i) { return i > 0 ? T(nd[i].sum) : T(lf[-i].sum); }
 [[gnu::always_inline]] static unsigned ifr(int i) { return i > 0 ? nd[i].fr : (i < 0 ? lf[-i].len : 0); }
 [[gnu::always_inline]] static unsigned ibk(int i) { return i > 0 ? nd[i].bk : (i < 0 ? lf[-i].len : 0); }
 // 先頭 (末尾) の 2 枚の葉の長さの和が 2D 未満か。葉が 1 枚だけの部分木では偽。
 [[gnu::always_inline]] static bool ifr_bad(int i) { return i > 0 && (nd[i].bad & 1); }
 [[gnu::always_inline]] static bool ibk_bad(int i) { return i > 0 && (nd[i].bad & 2); }
 [[gnu::always_inline]] static bool same_elem(char a, char b) { return a == b; }
 // 葉 x の積と表を作る。
 [[gnu::always_inline]] static T leaf_build(Leaf& x, int n) { return Hash61Char::build_leaf<CAP>(x.a, n, x.aux); }
 // 葉 i の [l, r) の積。
 [[gnu::always_inline]] static T leaf_range(int i, int l, int r) { return Hash61Char::leaf_prod<CAP>(lf[i].a, lf[i].aux, lf[i].len, l, r); }
 static int new_leaf() {
  lf.emplace_back();
  return int(lf.size() - 1);
 }
 static int new_node() {
  nd.emplace_back();
  return int(nd.size() - 1);
 }
 static int copy_node(int i) {
  const int j= new_node();
  nd[j]= nd[i];
  return j;
 }
 // 要素の列 p[0, len) から葉を作る。len は 1 以上 CAP 以下。
 static int make_leaf(const char* p, int len) {
  const int i= new_leaf();
  Leaf& x= lf[i];
  std::copy(p, p + len, x.a);
  x.len= (L8)len;
  x.sum= leaf_build(x, len);
  return -i;
 }
 static int make_leaf1(char v) {
  const int i= new_leaf();
  Leaf& x= lf[i];
  x.a[0]= v, x.len= 1;
  x.sum= leaf_build(x, 1);
  return -i;
 }
 [[gnu::always_inline]] static void update(int i) {
  const int l= nd[i].ch[0], r= nd[i].ch[1];
  nd[i].sz= isz(l) + isz(r);
  nd[i].lc= ilc(l) + ilc(r);
  nd[i].fr= (L8)ifr(l), nd[i].bk= (L8)ibk(r);
  // 先頭の 2 枚が左の子の中にあるならその旗、左の子が葉なら (左の葉, 右の子の先頭) の和で決める。末尾も同じ。
  const bool fb= l > 0 ? (nd[l].bad & 1) : ifr(l) + ifr(r) < CAP;
  const bool bb= r > 0 ? (nd[r].bad & 2) : ibk(l) + ibk(r) < CAP;
  nd[i].bad= (unsigned char)(fb | bb << 1);
  nd[i].sum= Hash61Char::op(isum(l), isum(r));
 }
 // i と右の子 r を左回転する (どちらも自分が持っている節)。r が新しい根になる。
 [[gnu::always_inline]] static int rot_left(int i, int r) {
  nd[i].ch[1]= nd[r].ch[0];
  update(i);
  nd[r].ch[0]= i;
  update(r);
  return r;
 }
 [[gnu::always_inline]] static int rot_right(int i, int l) {
  nd[i].ch[0]= nd[l].ch[1];
  update(i);
  nd[l].ch[1]= i;
  update(l);
  return l;
 }
 static constexpr unsigned RATIO= 4;
 // 左右の葉の数の比が RATIO 以下か。
 [[gnu::always_inline]] static bool like(unsigned a, unsigned b) { return a <= b * RATIO && b <= a * RATIO; }
 // 葉の数の比が RATIO を超えた節 i (自分が持っている) を回転で直す。子は写してから触る。
 // 1 回転したあとの両側 (内側の節と新しい根) が釣り合うかを確かめ、釣り合わなければ内側の節の根を
 // 新しい根にする 2 回転にする (Blelloch らの重み平衡の join の直し方と同じ)。
 static int rebalance(int i) {
  const int l= nd[i].ch[0], r= nd[i].ch[1];
  const unsigned ll= ilc(l), rl= ilc(r);
  if(ll > rl * RATIO) {
   const int a= nd[l].ch[0], b= nd[l].ch[1];
   const unsigned as= ilc(a), bs= ilc(b);
   if(like(as, bs + rl) && like(bs, rl)) {  // 1 回転 (右)
    const int nl= copy_node(l);
    nd[i].ch[0]= b, nd[i].ch[1]= r, update(i);
    nd[nl].ch[0]= a, nd[nl].ch[1]= i, update(nl);
    return nl;
   }
   const int bl= nd[b].ch[0], br= nd[b].ch[1];  // 2 回転 (右)
   const int nl= copy_node(l), nm2= copy_node(b);
   nd[i].ch[0]= br, nd[i].ch[1]= r, update(i);
   nd[nl].ch[0]= a, nd[nl].ch[1]= bl, update(nl);
   nd[nm2].ch[0]= nl, nd[nm2].ch[1]= i, update(nm2);
   return nm2;
  }
  if(rl > ll * RATIO) {
   const int c= nd[r].ch[0], d= nd[r].ch[1];
   const unsigned cs= ilc(c), ds= ilc(d);
   if(like(ll, cs) && like(ll + cs, ds)) {  // 1 回転 (左)
    const int nr= copy_node(r);
    nd[i].ch[1]= c, update(i);
    nd[nr].ch[0]= i, update(nr);
    return nr;
   }
   const int cl= nd[c].ch[0], cr= nd[c].ch[1];  // 2 回転 (左)
   const int nr= copy_node(r), nm2= copy_node(c);
   nd[i].ch[1]= cl, update(i);
   nd[nr].ch[0]= cr, nd[nr].ch[1]= d, update(nr);
   nd[nm2].ch[0]= i, nd[nm2].ch[1]= nr, update(nm2);
   return nm2;
  }
  return i;
 }
 // 2 つの木を葉の数の比が 4 以下になるまで重い方の背を下りてつなぐ。どちらも空でないこと。
 static int join(int a, int b) {
  if(!a) return b;
  if(!b) return a;
  const unsigned sa= ilc(a), sb= ilc(b);
  if(sa > sb * 4) {
   const int na= copy_node(a);
   nd[na].ch[1]= join(nd[a].ch[1], b);
   update(na);
   return rebalance(na);
  }
  if(sb > sa * 4) {
   const int nb= copy_node(b);
   nd[nb].ch[0]= join(a, nd[b].ch[0]);
   update(nb);
   return rebalance(nb);
  }
  const int i= new_node();
  nd[i].ch[0]= a, nd[i].ch[1]= b, update(i);
  return i;
 }
 // 木 i の末尾 (先頭) の葉を外して out に入れ、残りの木を返す。
 static int pop_last(int i, int& out) {
  if(i < 0) {
   out= i;
   return 0;
  }
  const int r= nd[i].ch[1];
  if(r < 0) {
   out= r;
   return nd[i].ch[0];
  }
  const int nr= pop_last(r, out);
  const int ni= copy_node(i);
  nd[ni].ch[1]= nr;
  update(ni);
  return rebalance(ni);
 }
 // 木 i の先頭の 2 枚の葉を 1 枚にまとめて返す (和が 2D 未満のとき呼ぶ)。i は 2 枚以上の葉を持つ。
 static int glue_first2(int i) {
  const int ni= copy_node(i);
  const int l= nd[ni].ch[0];
  if(l < 0) {
   int w;
   const int nr= pop_first(nd[ni].ch[1], w);
   const int z= glue(l, w);
   if(!nr) return z;
   nd[ni].ch[0]= z, nd[ni].ch[1]= nr;
  } else nd[ni].ch[0]= glue_first2(l);
  update(ni);
  return rebalance(ni);
 }
 // 木 i の末尾の 2 枚の葉を 1 枚にまとめて返す。i は 2 枚以上の葉を持つ。
 static int glue_last2(int i) {
  const int ni= copy_node(i);
  const int r= nd[ni].ch[1];
  if(r < 0) {
   int w;
   const int nl= pop_last(nd[ni].ch[0], w);
   const int z= glue(w, r);
   if(!nl) return z;
   nd[ni].ch[0]= nl, nd[ni].ch[1]= z;
  } else nd[ni].ch[1]= glue_last2(r);
  update(ni);
  return rebalance(ni);
 }
 static int pop_first(int i, int& out) {
  if(i < 0) {
   out= i;
   return 0;
  }
  const int l= nd[i].ch[0];
  if(l < 0) {
   out= l;
   return nd[i].ch[1];
  }
  const int nl= pop_first(l, out);
  const int ni= copy_node(i);
  nd[ni].ch[0]= nl;
  update(ni);
  return rebalance(ni);
 }
 // 2 つの葉を 1 つにまとめる (和が CAP 以下であること)。
 static int glue(int x, int y) {
  const int xi= -x, yi= -y;
  const int lx= lf[xi].len, ly= lf[yi].len, tot= lx + ly;
  const int z= new_leaf();
  Leaf& Z= lf[z];
  std::copy(lf[xi].a, lf[xi].a + lx, Z.a);
  std::copy(lf[yi].a, lf[yi].a + ly, Z.a + lx);
  Z.len= (L8)tot;
  Z.sum= Hash61Char::glue_leaf<CAP>(lf[xi].a, lx, lf[xi].aux, lf[yi].a, ly, lf[yi].aux, Z.aux);
  return -z;
 }
 // 2 つの木をつなぐ。境目の 2 枚の葉の長さの和が 2D 以上なら join だけでよい (片方が短くても、もう片方が長ければよい)。
 // 和が 2D に届かないときは、高い方の背を下りて境目まで行き、2 枚を 1 枚にまとめる (和が 2D 未満なので必ず 1 枚に収まる)。
 // まとめた葉は元の 2 枚より長いので、隣の葉との和も 2D 以上のまま。
 static int merge(int a, int b) {
  if(!a) return b;
  if(!b) return a;
  if(ibk(a) + ifr(b) >= CAP) return join(a, b);
  return merge_seam(a, b);
 }
 // 高い方の背を下りて境目の葉まで行き、葉どうしをまとめて戻りに直す。境目の 2 枚の和が 2D 未満であること。
 static int merge_seam(int a, int b) {
  if(a < 0 && b < 0) return glue(a, b);
  if(ilc(a) >= ilc(b)) {
   const int na= copy_node(a);
   nd[na].ch[1]= merge_seam(nd[a].ch[1], b);
   update(na);
   return rebalance(na);
  }
  const int nb= copy_node(b);
  nd[nb].ch[0]= merge_seam(a, nd[b].ch[0]);
  update(nb);
  return rebalance(nb);
 }
 // i を先頭から k 個で割る (0 < k < size(i))。0 番は左、1 番は右を返す。
 static std::pair<int, int> split_(int i, unsigned k) {
  if(i < 0) {
   const int xi= -i, len= lf[xi].len;
   const int ai= new_leaf(), bi= new_leaf();
   Leaf& A= lf[ai];
   Leaf& B= lf[bi];
   std::copy_n(lf[xi].a, k, A.a);
   std::copy_n(lf[xi].a + k, len - k, B.a);
   A.len= (L8)k, B.len= (L8)(len - k);
   auto [sa, sb]= Hash61Char::split_leaf<CAP>(lf[xi].a, len, lf[xi].aux, (int)k, A.aux, B.aux);
   A.sum= sa, B.sum= sb;
   return {-ai, -bi};
  }
  const int l= nd[i].ch[0], r= nd[i].ch[1];
  const unsigned ls= isz(l);
  if(k < ls) {
   auto [a, b]= split_(l, k);
   int rb= join(b, r);
   // 割った所の隣り合う 2 枚の和が 2D に届かなければ 1 枚にまとめる。左の結果の末尾は下で確かめてある。
   if(ifr_bad(rb)) rb= glue_first2(rb);
   return {a, rb};
  }
  if(k > ls) {
   auto [a, b]= split_(r, k - ls);
   int la= join(l, a);
   if(ibk_bad(la)) la= glue_last2(la);
   return {la, b};
  }
  return {l, r};
 }
 // i の先頭 k 個の木 (0 < k < size(i))。切って捨てる側は組まない。
 static int take_(int i, unsigned k) {
  if(i < 0) {
   const int xi= -i;
   const int ai= new_leaf();
   Leaf& A= lf[ai];
   std::copy_n(lf[xi].a, k, A.a);
   A.len= (L8)k;
   A.sum= Hash61Char::take_leaf<CAP>(lf[xi].a, lf[xi].len, lf[xi].aux, (int)k, A.aux);
   return -ai;
  }
  const int l= nd[i].ch[0], r= nd[i].ch[1];
  const unsigned ls= isz(l);
  if(k < ls) return take_(l, k);
  if(k == ls) return l;
  const int t= take_(r, k - ls);
  int res= join(l, t);
  // 切った葉の手前の 2 枚の和が 2D に届かなければ 1 枚にまとめる。
  if(ibk_bad(res)) res= glue_last2(res);
  return res;
 }
 [[gnu::always_inline]] static char get_at(int i, unsigned k) {
  while(i > 0) {
   const int l= nd[i].ch[0];
   const unsigned ls= isz(l);
   if(k < ls) i= l;
   else {
    k-= ls;
    i= nd[i].ch[1];
   }
  }
  return lf[-i].a[k];
 }
 static T prod_(int i, unsigned l, unsigned r) {
  if(l >= r) return Hash61Char::ti();
  if(i < 0) return leaf_range(-i, (int)l, (int)r);
  const int a= nd[i].ch[0], b= nd[i].ch[1];
  const unsigned asz= isz(a);
  if(l == 0 && r == isz(i)) return isum(i);
  if(r <= asz) return prod_(a, l, r);
  if(asz <= l) return prod_(b, l - asz, r - asz);
  return Hash61Char::op(prod_(a, l, asz), prod_(b, 0, r - asz));
 }
 // 部分木 i の先頭 m 個の積。
 static T prefix_(int i, unsigned m) {
  if(m == 0) return Hash61Char::ti();
  if(i < 0) return leaf_range(-i, 0, (int)m);
  const int l= nd[i].ch[0];
  const unsigned ls= isz(l);
  if(m <= ls) return prefix_(l, m);
  return Hash61Char::op(isum(l), prefix_(nd[i].ch[1], m - ls));
 }
 // 同じ木の [a, a + m) と [b, b + m) が要素で等しいか。m が葉の大きさほど (小さい) とき用。
 // 葉を 1 つずつ進めて、葉の中は memcmp で比べる。
 static bool eq_walk(int i, unsigned a, unsigned b, unsigned m) {
  while(m > 0) {
   if(a == b) return true;
   int x= i, y= i;
   unsigned px= a, py= b;
   while(x > 0) {
    const int l= nd[x].ch[0];
    const unsigned ls= isz(l);
    if(px < ls) x= l;
    else px-= ls, x= nd[x].ch[1];
   }
   while(y > 0) {
    const int l= nd[y].ch[0];
    const unsigned ls= isz(l);
    if(py < ls) y= l;
    else py-= ls, y= nd[y].ch[1];
   }
   const Leaf& X= lf[-x];
   const Leaf& Y= lf[-y];
   const unsigned q= std::min<unsigned>(m, std::min<unsigned>((unsigned)X.len - px, (unsigned)Y.len - py));
   if(std::memcmp(X.a + px, Y.a + py, q) != 0) return false;
   a+= q, b+= q, m-= q;
  }
  return true;
 }
 // 同じ木の 2 つの区間を、そろった節ごとに飛ばして比べるための、区間を左から「節の全体」と「葉の切れ端」に
 // 分けるカーソル。最初は左端だけ降り、右側の残りは積んでおく (食い違いが早ければ右は降りない)。
 struct Cursor {
  int c, off, len, n;  // 今のチャンクと、積んだ残りの数
  int sn[64], sl[64], sr[64];
  [[gnu::always_inline]] void push(int i, unsigned l, unsigned r) { sn[n]= i, sl[n]= (int)l, sr[n]= (int)r, ++n; }
  [[gnu::always_inline]] void pull(int i, unsigned l, unsigned r) {
   while(i > 0) {
    if(l == 0 && r == isz(i)) break;
    const int a= nd[i].ch[0];
    const unsigned asz= isz(a);
    if(r <= asz) {
     i= a;
     continue;
    }
    if(asz <= l) {
     l-= asz, r-= asz, i= nd[i].ch[1];
     continue;
    }
    push(nd[i].ch[1], 0, r - asz);
    r= asz, i= a;
   }
   c= i, off= (int)l, len= (int)(r - l);
  }
  [[gnu::always_inline]] void init(int i, unsigned l, unsigned r) { n= 0, pull(i, l, r); }
  [[gnu::always_inline]] bool advance() {
   if(n == 0) return false;
   --n, pull(sn[n], (unsigned)sl[n], (unsigned)sr[n]);
   return true;
  }
 };
 // 節 ca の [oa, oa + m) と、節または葉 cb の [ob, ob + m) を比べる。先頭がそろった節はハッシュごとに飛ばす。
 static int lcp_seg(int ca, int oa, int cb, int ob, unsigned m) {
  if(m == 0) return 0;
  if(ca == cb && oa == ob) return int(m);
  if(ca < 0 && cb < 0) {
   const Leaf& A= lf[-ca];
   const Leaf& B= lf[-cb];
   if(std::memcmp(A.a + oa, B.a + ob, m) == 0) return int(m);
   unsigned t= 0;
   while(A.a[oa + t] == B.a[ob + t]) ++t;
   return int(t);
  }
  if(ca > 0 && cb > 0 && oa == 0 && ob == 0) {
   if(m == isz(ca) && m == isz(cb)) {
    if(same_value(isum(ca), isum(cb))) return int(m);
   } else if(m == isz(ca)) {
    if(same_value(isum(ca), prefix_(cb, m))) return int(m);
   } else if(m == isz(cb)) {
    if(same_value(prefix_(ca, m), isum(cb))) return int(m);
   }
  }
  if(ca > 0) {
   const int la= nd[ca].ch[0];
   const unsigned sa= isz(la);
   if((unsigned)oa + m <= sa) return lcp_seg(la, oa, cb, ob, m);
   if((unsigned)oa >= sa) return lcp_seg(nd[ca].ch[1], oa - (int)sa, cb, ob, m);
   const unsigned k= sa - (unsigned)oa;
   const int r1= lcp_seg(la, oa, cb, ob, k);
   if(r1 < int(k)) return r1;
   return int(k) + lcp_seg(nd[ca].ch[1], 0, cb, ob + (int)k, m - k);
  }
  const int lb= nd[cb].ch[0];
  const unsigned sb= isz(lb);
  if((unsigned)ob + m <= sb) return lcp_seg(ca, oa, lb, ob, m);
  if((unsigned)ob >= sb) return lcp_seg(ca, oa, nd[cb].ch[1], ob - (int)sb, m);
  const unsigned k= sb - (unsigned)ob;
  const int r1= lcp_seg(ca, oa, lb, ob, k);
  if(r1 < int(k)) return r1;
  return int(k) + lcp_seg(ca, oa + (int)k, nd[cb].ch[1], 0, m - k);
 }
 // 同じ木 i の [l1, r1) と [l2, r2) の最長共通接頭辞。区間の切れ端をそろえて、節ごとに飛ばす。
 static int lcp_same(int i, unsigned l1, unsigned r1, unsigned l2, unsigned r2) {
  const int lim= int(std::min(r1 - l1, r2 - l2));
  if(lim <= 0) return 0;
  if(l1 == l2) return lim;
  Cursor a, b;
  a.init(i, l1, r1), b.init(i, l2, r2);
  int matched= 0;
  while(true) {
   const int m= std::min(a.len, b.len);
   const int got= lcp_seg(a.c, a.off, b.c, b.off, (unsigned)m);
   matched+= got;
   if(got < m) return matched;
   if(m == a.len) {
    if(!a.advance()) return matched;
   } else a.off+= m, a.len-= m;
   if(m == b.len) {
    if(!b.advance()) return matched;
   } else b.off+= m, b.len-= m;
  }
 }
 // 木 i の位置 k を含む葉と、葉の中の位置を返す。
 [[gnu::always_inline]] static void leaf_pos(int i, unsigned k, int& leaf, unsigned& off) {
  while(i > 0) {
   const int l= nd[i].ch[0];
   const unsigned ls= isz(l);
   if(k < ls) i= l;
   else k-= ls, i= nd[i].ch[1];
  }
  leaf= -i, off= k;
 }
 // 区間を節と葉の列に分けるための 1 切れ。c が正なら節 (off は 0)、負なら葉の [off, off + len)。
 struct Piece {
  int c;
  unsigned off, len;
 };
 // 範囲 [l, r) を、左から順に取り出せるよう右の切れから積む (st[--n] で左から出る)。
 static void push_pieces(int i, unsigned l, unsigned r, Piece* st, int& n) {
  while(true) {
   if(i == 0) return;
   if(l == 0 && r == isz(i)) {
    st[n++]= {i, 0, r};
    return;
   }
   if(i < 0) {
    st[n++]= {i, l, r - l};
    return;
   }
   const int a= nd[i].ch[0];
   const unsigned asz= isz(a);
   if(r <= asz) {
    i= a;
    continue;
   }
   if(asz <= l) {
    l-= asz, r-= asz, i= nd[i].ch[1];
    continue;
   }
   push_pieces(nd[i].ch[1], 0, r - asz, st, n);
   r= asz, i= a;
  }
 }
 // 葉 c の [off, off + len) の積。
 [[gnu::always_inline]] static T leaf_piece(int c, unsigned off, unsigned len) {
  return Hash61Char::leaf_prod<CAP>(lf[-c].a, lf[-c].aux, lf[-c].len, (int)off, (int)(off + len));
 }
 // 2 本の木の区間 [oa, oa + lim) と [ob, ob + lim) の最長共通接頭辞。ハッシュは食い違っていること。
 // 区間を節と葉の列に分け、左から長さをそろえて比べる。そろった節はハッシュ 1 回で飛ばし、食い違う節は
 // 子に降りる。節の長さは 64 以上で葉は 64 以下なので、長さが違えば長い方の節を割ればよい。
 // budget を使い切ったら -1 を返し、そこまで一致した長さを matched に入れる (呼ぶ側が二分探索に切り替える)。
 static int lcp_walk(int a, unsigned oa, int b, unsigned ob, unsigned lim, int budget, unsigned& matched) {
  Piece sa[320], sb[320];
  int na= 0, nb= 0;
  push_pieces(a, oa, oa + lim, sa, na), push_pieces(b, ob, ob + lim, sb, nb);
  Piece A= sa[--na], B= sb[--nb];
  matched= 0;
  while(budget-- > 0) {
   if(A.len > B.len && A.c > 0) {  // A の節を割る
    const int r= nd[A.c].ch[1];
    sa[na++]= {r, 0, isz(r)};
    const int l= nd[A.c].ch[0];
    A= {l, 0, isz(l)};
    continue;
   }
   if(B.len > A.len && B.c > 0) {  // B の節を割る
    const int r= nd[B.c].ch[1];
    sb[nb++]= {r, 0, isz(r)};
    const int l= nd[B.c].ch[0];
    B= {l, 0, isz(l)};
    continue;
   }
   const unsigned m= std::min(A.len, B.len);
   bool eq;
   if(A.c > 0 && B.c > 0) eq= same_value(isum(A.c), isum(B.c));
   else if(A.c > 0) eq= same_value(isum(A.c), leaf_piece(B.c, B.off, B.len));
   else if(B.c > 0) eq= same_value(leaf_piece(A.c, A.off, A.len), isum(B.c));
   else {
    const char* X= lf[-A.c].a + A.off;
    const char* Y= lf[-B.c].a + B.off;
    if(std::memcmp(X, Y, m) != 0) {
     unsigned t= 0;
     while(X[t] == Y[t]) ++t;
     return int(matched + t);
    }
    eq= true;
   }
   if(!eq) {  // 食い違う: 節を子に降りる (葉はそのまま)。どちらかは必ず節。
    if(A.c > 0) {
     const int r= nd[A.c].ch[1];
     sa[na++]= {r, 0, isz(r)};
     const int l= nd[A.c].ch[0];
     A= {l, 0, isz(l)};
    }
    if(B.c > 0) {
     const int r= nd[B.c].ch[1];
     sb[nb++]= {r, 0, isz(r)};
     const int l= nd[B.c].ch[0];
     B= {l, 0, isz(l)};
    }
    continue;
   }
   matched+= m;
   if(m == A.len) {
    if(na == 0) return int(matched);
    A= sa[--na];
   } else A.off+= m, A.len-= m;
   if(m == B.len) {
    if(nb == 0) return int(matched);
    B= sb[--nb];
   } else B.off+= m, B.len-= m;
  }
  return -1;
 }
 // 2 本の木の、oa からと ob からの最長共通接頭辞 (lim 文字まで)。木を写さずに比べる
 // (同じ木の 2 つの区間でもよい)。先頭の葉を直接比べ、残りの全体のハッシュが一致すればそこで終わる。
 // 食い違うときは節と葉の列を左から比べて最初の食い違いまで降り、位置がずれて刻みが合わずに
 // 回数が伸びるときは、一致した長さからハッシュの倍探索と二分探索に切り替える。
 static int lcp_range(int a, unsigned oa, int b, unsigned ob, unsigned lim) {
  if(lim == 0) return 0;
  if(a == b && oa == ob) return int(lim);
  int xa, xb;
  unsigned pa, pb;
  leaf_pos(a, oa, xa, pa), leaf_pos(b, ob, xb, pb);
  const unsigned m0= std::min(lim, std::min<unsigned>(lf[xa].len - pa, lf[xb].len - pb));
  const char* X= lf[xa].a + pa;
  const char* Y= lf[xb].a + pb;
  if(std::memcmp(X, Y, m0) != 0) {
   unsigned t= 0;
   while(X[t] == Y[t]) ++t;
   return int(t);
  }
  if(m0 == lim) return int(lim);
  const unsigned oa2= oa + m0, ob2= ob + m0, rem= lim - m0;
  // 残りの全体のハッシュが一致すれば、そこまで等しい。
  if(same_value(prod_of(a, oa2, oa2 + rem), prod_of(b, ob2, ob2 + rem))) return int(lim);
  unsigned lg= 0;
  for(unsigned t= rem; t > 1; t>>= 1) ++lg;
  unsigned matched= 0;
  if(int got= lcp_walk(a, oa2, b, ob2, rem, int(16 * lg + 64), matched); got >= 0) return int(m0 + got);
  // 予算を使い切った: 残りをハッシュの倍探索と二分探索で求める (残りの全体は一致しない)。
  const unsigned base= m0 + matched, rest= lim - base;
  auto eq= [&](unsigned m) { return same_value(prod_of(a, oa + base, oa + base + m), prod_of(b, ob + base, ob + base + m)); };
  unsigned ok= 0, ng= rest;
  for(unsigned m= 1; m < rest; m<<= 1) {
   if(!eq(m)) {
    ng= m;
    break;
   }
   ok= m;
  }
  while(ng - ok > 1) {
   const unsigned m= (ok + ng) / 2;
   (eq(m) ? ok : ng)= m;
  }
  return int(base + ok);
 }
 // 2 本の木の最長共通接頭辞。形がそろっている所は節ごとに飛ばし、そろわない所は先頭の積の二分探索で求める。
 // 左の部分木の大きさが同じときは、まず積 (ハッシュ) を比べて、一致すれば左を丸ごと飛ばす。
 static int lcp_pair(int i, int j) {
  if(i == j) return int(std::min(isz(i), isz(j)));
  if(!i || !j) return 0;
  if(i < 0 && j < 0) {
   const int xi= -i, yj= -j, m= int(std::min(lf[xi].len, lf[yj].len));
   int k= 0;
   while(k < m && same_elem(lf[xi].a[k], lf[yj].a[k])) ++k;
   return k;
  }
  if(i > 0 && j > 0) {
   const int li= nd[i].ch[0], lj= nd[j].ch[0];
   const int si= isz(li), sj= isz(lj);
   if(si == sj) {
    if(same_value(isum(li), isum(lj))) return si + lcp_pair(nd[i].ch[1], nd[j].ch[1]);
    const int k= lcp_pair(li, lj);
    if(k < si) return k;
    return si + lcp_pair(nd[i].ch[1], nd[j].ch[1]);
   }
  }
  const int lim= int(std::min(isz(i), isz(j)));
  auto eq= [&](int m) { return same_value(prefix_(i, (unsigned)m), prefix_(j, (unsigned)m)); };
  if(eq(lim)) return lim;
  int ok= 0, ng= lim + 1;
  for(long long m= 1; m <= lim; m*= 2)
   if(!eq((int)m)) {
    ng= (int)m;
    break;
   } else ok= (int)m;
  while(ng - ok > 1) {
   const int m= (ok + ng) / 2;
   (eq(m) ? ok : ng)= m;
  }
  return ok;
 }
 template <class F> static int build_leaves(const F& at, int n) {
  const int nl= (n + CAP - 1) / CAP;
  std::vector<int> st(nl + 1);
  for(int j= 0; j <= nl; ++j) st[j]= std::min(j * CAP, n);
  if(nl >= 2 && st[nl] - st[nl - 1] < DD) st[nl - 1]= n - DD;  // 末尾の葉が短いときは、前の葉を縮めて D 個にする
  std::vector<int> ls(nl);
  for(int j= 0; j < nl; ++j) {
   const int li= new_leaf();
   Leaf& x= lf[li];
   for(int k= st[j]; k < st[j + 1]; ++k) x.a[k - st[j]]= at(k);
   x.len= (L8)(st[j + 1] - st[j]);
   x.sum= leaf_build(x, st[j + 1] - st[j]);
   ls[j]= -li;
  }
  return build_tree(ls, 0, nl);
 }
 static int build_tree(const std::vector<int>& ls, int l, int r) {
  if(r - l == 1) return ls[l];
  const int m= (l + r) / 2;
  const int a= build_tree(ls, l, m), b= build_tree(ls, m, r);
  const int i= new_node();
  nd[i].ch[0]= a, nd[i].ch[1]= b, update(i);
  return i;
 }
 static void dump_(int i, std::string& out) {
  if(i < 0) {
   out.append(lf[-i].a, lf[-i].len);
   return;
  }
  dump_(nd[i].ch[0], out), dump_(nd[i].ch[1], out);
 }
 // 渡した根から届く節と葉に印を付け、置き場の前へ詰める。根の番号は書き換える。
 static void gc_roots(const std::vector<int*>& roots) {
  const std::size_t before= nd.size() * NODE_UNITS + lf.size() * LEAF_UNITS;
  std::vector<char> mi(nd.size()), ml(lf.size());
  std::vector<int> st;
  for(int* r: roots) st.push_back(*r);
  while(!st.empty()) {
   const int c= st.back();
   st.pop_back();
   if(c > 0) {
    if(mi[c]) continue;
    mi[c]= 1, st.push_back(nd[c].ch[0]), st.push_back(nd[c].ch[1]);
   } else if(c < 0) ml[-c]= 1;
  }
  std::vector<int> ni(nd.size()), nj(lf.size());
  int k= 1, kl= 1;
  for(std::size_t i= 1; i < nd.size(); ++i)
   if(mi[i]) ni[i]= k++;
  for(std::size_t i= 1; i < lf.size(); ++i)
   if(ml[i]) nj[i]= kl++;
  auto remap= [&](int c) { return c > 0 ? ni[c] : c < 0 ? -nj[-c] : 0; };
  for(std::size_t i= 1; i < nd.size(); ++i)
   if(mi[i]) {
    Node n= nd[i];
    n.ch[0]= remap(n.ch[0]), n.ch[1]= remap(n.ch[1]);
    nd[ni[i]]= n;
   }
  for(std::size_t i= 1; i < lf.size(); ++i)
   if(ml[i]) lf[nj[i]]= lf[i];
  nd.resize(k), lf.resize(kl);
  for(int* r: roots) *r= remap(*r);
  const std::size_t live= nd.size() * NODE_UNITS + lf.size() * LEAF_UNITS;
  gc_at= std::max<std::size_t>(std::size_t(1) << 22, (2 * live > before ? 4 : 2) * live);
 }
 // ---- PersistentString から使う口 ----
 static int build(const char* p, int n) {
  if(n <= 0) return 0;
  return build_leaves([&](int i) { return p[i]; }, n);
 }
 static int build_n(int n, char c) {
  if(n <= 0) return 0;
  return build_leaves([&](int) { return c; }, n);
 }
 static int single(char c) { return make_leaf1(c); }
 static int size_of(int i) { return int(isz(i)); }
 [[gnu::always_inline]] static char element_at(int i, int k) { return get_at(i, (unsigned)k); }
 static T prod_of(int i, unsigned l, unsigned r) {
  if(l >= r) return Hash61Char::ti();
  return prod_(i, l, r);
 }
 static T all_prod(int i) { return i ? isum(i) : Hash61Char::ti(); }
 // 2 本の木の最長共通接頭辞。先に短い方の長さまでが一致するかを 1 回の積で見る (長い一致をすぐ返す)。
 static int lcp_of(int a, int b) {
  if(a == b) return int(isz(a));
  const int lim= int(std::min(isz(a), isz(b)));
  if(lim <= 0) return 0;
  if(same_value(prod_of(a, 0, (unsigned)lim), prod_of(b, 0, (unsigned)lim))) return lim;
  return lcp_pair(a, b);
 }
 // 先頭の k 個と残りに割る。0 <= k <= size の外は端に丸める。
 static std::pair<int, int> split(int i, unsigned k) {
  const unsigned n= isz(i);
  if(k >= n) return {i, 0};
  if(k == 0) return {0, i};
  return split_(i, k);
 }
 // 先頭の k 個だけの木。k が大きさ以上ならそのまま。
 static int take(int i, unsigned k) {
  if(k >= isz(i)) return i;
  if(k == 0) return 0;
  return take_(i, k);
 }
 static std::string to_string(int i) {
  std::string out;
  out.reserve(isz(i));
  if(i) dump_(i, out);
  return out;
 }
 // 置き場が前の gc のあとに生きていた量の 2 倍 (半分より多くが生き残ったときは 4 倍、少なくとも 2^22 を
 // 16 byte と数えた量) まで伸びたら真。
 static bool pool_empty() { return nd.size() * NODE_UNITS + lf.size() * LEAF_UNITS >= gc_at; }
};
}  // namespace persistent_string_internal
// 永続文字列。版をいくつも残せる文字列で、切り貼りは新しい木を作って古い版と中身を共有する。
// 文字は char (符号なしの値でハッシュに入る)。位置と長さは int で、0 <= 位置 <= size() を前提にする (std::string と同じく範囲は確かめない)。
// 一致と大小はハッシュで決めるので、ごく低い確率で違う文字列を同じと答える (1 回の比べで長さ / 2^61 ほど)。
class PersistentString {
 using Tree= persistent_string_internal::StringTree;
 public:
 PersistentString()= default;
 explicit PersistentString(std::string_view s) { root= Tree::build(s.data(), int(s.size())); }
 // c を n 個並べた文字列。
 PersistentString(int n, char c) { root= Tree::build_n(n, c); }
 int size() const { return Tree::size_of(root); }
 bool empty() const { return root == 0; }
 char operator[](int k) const { return Tree::element_at(root, k); }
 std::string to_string() const { return Tree::to_string(root); }
 // 位置 pos から len 文字 (len を省くか、pos + len が末尾を超えるときは末尾まで)。
 PersistentString substr(int pos, int len= -1) const {
  const int n= size();
  if(len < 0 || pos + len > n) len= n - pos;
  if(len <= 0) return PersistentString();
  if(pos == 0 && len == n) return *this;
  const int p= Tree::take(root, unsigned(pos + len));
  return of(Tree::split(p, unsigned(pos)).second);
 }
 // s を末尾 (先頭) につなぐ。版を共有するので、どれも O(log n)。
 PersistentString& operator+=(const PersistentString& rhs) {
  root= Tree::merge(root, rhs.root);
  return *this;
 }
 PersistentString& operator+=(std::string_view rhs) {
  root= Tree::merge(root, Tree::build(rhs.data(), int(rhs.size())));
  return *this;
 }
 friend PersistentString operator+(const PersistentString& a, const PersistentString& b) { return of(Tree::merge(a.root, b.root)); }
 friend PersistentString operator+(const PersistentString& a, std::string_view b) { return of(Tree::merge(a.root, Tree::build(b.data(), int(b.size())))); }
 friend PersistentString operator+(std::string_view a, const PersistentString& b) { return of(Tree::merge(Tree::build(a.data(), int(a.size())), b.root)); }
 // 位置 pos に x を挿む (0 <= pos <= size)。
 PersistentString& insert(int pos, const PersistentString& x) {
  auto [l, r]= Tree::split(root, unsigned(pos));
  root= Tree::merge(Tree::merge(l, x.root), r);
  return *this;
 }
 PersistentString& insert(int pos, std::string_view x) { return insert(pos, of(Tree::build(x.data(), int(x.size())))); }
 // 位置 pos から len 文字を消す (len が末尾を超えるときは末尾まで)。
 PersistentString& erase(int pos, int len) {
  const int n= size();
  if(len < 0 || pos + len > n) len= n - pos;
  if(len <= 0) return *this;
  auto [l, rest]= Tree::split(root, unsigned(pos));
  auto [mid, r]= Tree::split(rest, unsigned(len));
  root= Tree::merge(l, r);
  return *this;
 }
 void push_back(char c) { root= Tree::merge(root, Tree::single(c)); }
 void push_front(char c) { root= Tree::merge(Tree::single(c), root); }
 // どちらも size() >= 1 のときだけ使う。
 char pop_back() {
  auto [l, r]= Tree::split(root, unsigned(size() - 1));
  const char c= Tree::element_at(r, 0);
  root= l;
  return c;
 }
 char pop_front() {
  auto [l, r]= Tree::split(root, 1);
  const char c= Tree::element_at(l, 0);
  root= r;
  return c;
 }
 // 先頭の k 文字だけ残す (k が大きさ以上なら何もしない)。切って捨てる側は組まない。
 void truncate(int k) {
  root= Tree::take(root, k <= 0 ? 0u : unsigned(k));
 }
 friend bool operator==(const PersistentString& a, const PersistentString& b) {
  return a.root == b.root || (a.size() == b.size() && Tree::same_value(Tree::all_prod(a.root), Tree::all_prod(b.root)));
 }
 friend bool operator!=(const PersistentString& a, const PersistentString& b) { return !(a == b); }
 friend bool operator<(const PersistentString& a, const PersistentString& b) { return a.compare(b) < 0; }
 friend bool operator<=(const PersistentString& a, const PersistentString& b) { return a.compare(b) <= 0; }
 friend bool operator>(const PersistentString& a, const PersistentString& b) { return a.compare(b) > 0; }
 friend bool operator>=(const PersistentString& a, const PersistentString& b) { return a.compare(b) >= 0; }
 // 辞書順の大小。前が小さければ -1、等しければ 0、大きければ 1。
 int compare(const PersistentString& o) const {
  const int n1= size(), n2= o.size(), m= std::min(n1, n2);
  const int k= Tree::lcp_of(root, o.root);
  if(k == m) return (n1 > n2) - (n1 < n2);
  return Tree::element_at(root, k) < Tree::element_at(o.root, k) ? -1 : 1;
 }
 // 最長共通接頭辞の長さ。2 本の木を同時に降りる。
 int lcp(const PersistentString& o) const { return Tree::lcp_of(root, o.root); }
 // 辞書順の大小を範囲で比べる。std::string::compare(pos1, len1, o, pos2, len2) と同じ形で、
 // 自分の [pos1, pos1 + len1) と o の [pos2, pos2 + len2) を比べる (len が末尾を超えるときは末尾まで)。
 // 木を切り出さないので、問いごとに substr を作るより速く、置き場も伸びない。
 int compare(int pos1, int len1, const PersistentString& o, int pos2, int len2) const {
  const int n1= size(), n2= o.size();
  const int l1= len1 < 0 || pos1 + len1 > n1 ? n1 - pos1 : len1;
  const int l2= len2 < 0 || pos2 + len2 > n2 ? n2 - pos2 : len2;
  const int m= std::min(l1, l2);
  const int k= Tree::lcp_range(root, unsigned(pos1), o.root, unsigned(pos2), unsigned(m));
  if(k == m) return (l1 > l2) - (l1 < l2);
  return Tree::element_at(root, pos1 + k) < Tree::element_at(o.root, pos2 + k) ? -1 : 1;
 }
 // 自分の [pos1, pos1 + len1) と o の全体を比べる (std::string::compare(pos1, len1, str) と同じ形)。
 int compare(int pos1, int len1, const PersistentString& o) const { return compare(pos1, len1, o, 0, o.size()); }
 // 自分の [i, size()) と o の [j, o.size()) の最長共通接頭辞の長さ。
 int lcp(int i, const PersistentString& o, int j) const {
  const int lim= std::min(size() - i, o.size() - j);
  return Tree::lcp_range(root, unsigned(i), o.root, unsigned(j), unsigned(lim));
 }
 // 全体のハッシュ (前向き、法 2^61 - 1、文字は unsigned char の値)。基数は RollingHash::base() と同じ。
 std::uint64_t hash() const { return Tree::all_prod(root).h; }
 // [pos, pos + len) のハッシュ。len の丸めは substr と同じ (負か末尾を超えるときは末尾まで)。
 std::uint64_t hash(int pos, int len) const {
  const int n= size();
  if(len < 0 || pos + len > n) len= n - pos;
  if(len <= 0) return 0;
  return Tree::prod_of(root, unsigned(pos), unsigned(pos + len)).h;
 }
 bool starts_with(const PersistentString& o) const {
  return o.size() <= size() && Tree::same_value(Tree::prod_of(root, 0, unsigned(o.size())), Tree::all_prod(o.root));
 }
 bool starts_with(std::string_view v) const {
  const int len= int(v.size());
  return len <= size() && Tree::same_value(Tree::prod_of(root, 0, unsigned(len)), persistent_string_internal::Hash61Char::from_range(v.data(), len));
 }
 bool ends_with(const PersistentString& o) const {
  return o.size() <= size() && Tree::same_value(Tree::prod_of(root, unsigned(size() - o.size()), unsigned(size())), Tree::all_prod(o.root));
 }
 bool ends_with(std::string_view v) const {
  const int len= int(v.size());
  return len <= size() && Tree::same_value(Tree::prod_of(root, unsigned(size() - len), unsigned(size())), persistent_string_internal::Hash61Char::from_range(v.data(), len));
 }
 // [l, r) が回文か (空と 1 文字はいつも真)。前半の前向きのハッシュと、後半を逆から読んだハッシュを比べる。
 bool is_palindrome(int l, int r) const {
  const int len= r - l;
  if(len <= 1) return true;
  const int k= len / 2;
  return Tree::prod_of(root, unsigned(l), unsigned(l + k)).h == Tree::prod_of(root, unsigned(r - k), unsigned(r)).hr;
 }
 // 渡した版から届く節と葉だけを残して置き場を詰める。渡さなかった版は使えなくなる。
 static void gc(std::vector<PersistentString>& live) {
  std::vector<int*> rs;
  rs.reserve(live.size());
  for(auto& v: live) rs.push_back(&v.root);
  Tree::gc_roots(rs);
 }
 template <class... Rest> static void gc(PersistentString& v, Rest&... rest) {
  std::vector<int*> rs{&v.root, &rest.root...};
  Tree::gc_roots(rs);
 }
 // 置き場を詰めるとよい頃なら真。
 static bool pool_empty() { return Tree::pool_empty(); }
 private:
 int root= 0;
 static PersistentString of(int rt) {
  PersistentString s;
  s.root= rt;
  return s;
 }
};
namespace std {
// PersistentString を std::unordered_set と std::unordered_map の鍵に使えるようにする。
// == は長さも見るので、値は hash() をそのまま返してよい。
template <> struct hash<PersistentString> {
 std::size_t operator()(const PersistentString& s) const noexcept { return std::size_t(s.hash()); }
};
}
