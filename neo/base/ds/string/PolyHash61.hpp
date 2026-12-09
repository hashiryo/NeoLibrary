#pragma once
#include <array>
#include <cstdint>
#include "neo/base/ds/string/RollingHash.hpp"
// 連結した列の多項式ハッシュのモノイド monoid::PolyHash61。
// 値は前向きのハッシュ h、後ろ向きのハッシュ hr、基数の長さ乗 p を持ち、op((h1, hr1, p1), (h2, hr2, p2)) = (h1 p2 + h2, hr2 p1 + hr1, p1 p2)、ti() = (0, 0, 1)。法は 2^61 - 1。
// 基数は RollingHash::base() (プロセスごとの乱択の値) を使うので、SegmentTree に載せたときの区間 [l, r) の h は、同じ列を RollingHash に
// 渡した get(l, r) の値と一致する。値の型 T は == を持つので、PackedSequence の比べる口にそのまま載せられる。
// hr は区間を逆から読んだハッシュで、回文の判定に使える (区間 [l, m) の h と区間 [m2, r) の hr を比べる)。
// 1 文字の書き換えは SegmentTree::set で、そのあとの部分列の比較は prod で O(log n)。
// SegmentTree は値が 24 byte なので二分木の汎用の形で受ける。
// 葉に文字を詰める列の木 (PackedSequence) に載せるときは、要素の型 E = char と from_range を持つ PolyHash61Char を使う。
namespace monoid {
struct PolyHash61 {
 static constexpr std::uint64_t MOD= (std::uint64_t(1) << 61) - 1;
 struct T {
  std::uint64_t h, hr, p;
  bool operator==(const T& o) const { return h == o.h && hr == o.hr && p == o.p; }
 };
 static constexpr T ti() { return {0, 0, 1}; }
 [[gnu::always_inline]] static std::uint64_t mul(std::uint64_t a, std::uint64_t b) {
  const unsigned __int128 t= (unsigned __int128)a * b;
  const std::uint64_t r= (std::uint64_t(t) & MOD) + std::uint64_t(t >> 61);
  return r >= MOD ? r - MOD : r;
 }
 [[gnu::always_inline]] static std::uint64_t add(std::uint64_t a, std::uint64_t b) {
  const std::uint64_t r= a + b;
  return r >= MOD ? r - MOD : r;
 }
 [[gnu::always_inline]] static std::uint64_t sub(std::uint64_t a, std::uint64_t b) { return a >= b ? a - b : a + MOD - b; }
 [[gnu::always_inline]] static T op(T a, T b) { return {add(mul(a.h, b.p), b.h), add(mul(b.hr, a.p), a.hr), mul(a.p, b.p)}; }
 // 1 項だけの値。ハッシュは v を法で割った余り、後ろ向きも同じ、基数の長さ乗は基数。
 // 文字列の文字 c は from_char(c)、std::vector<T> の値は single(v) で作る。
 [[gnu::always_inline]] static T single(std::uint64_t v) {
  const std::uint64_t x= v % MOD;
  return {x, x, RollingHash::base()};
 }
 [[gnu::always_inline]] static T from_char(char c) { return single(std::uint64_t((unsigned char)c)); }
};
namespace poly_hash61_internal {
// 葉の一部の積のための基数の冪 (0..1024)。基数はプロセスごとの乱択なので、初めて使うときに 1 回だけ作る。
// 1024 より長い冪は 2 乗で作る (葉の容量は 2D で、ふつうは 1024 に届かない)。
inline std::uint64_t leaf_pow(int k) {
 static const std::array<std::uint64_t, 1025> t= [] {
  std::array<std::uint64_t, 1025> a{};
  a[0]= 1;
  const std::uint64_t B= RollingHash::base();
  for(int i= 0; i < 1024; ++i) a[i + 1]= PolyHash61::mul(a[i], B);
  return a;
 }();
 if(k <= 1024) return t[k];
 std::uint64_t r= 1, b= RollingHash::base();
 for(int e= k; e; e>>= 1, b= PolyHash61::mul(b, b))
  if(e & 1) r= PolyHash61::mul(r, b);
 return r;
}
}  // namespace poly_hash61_internal
// 葉に文字を詰める列の木 (PackedSequence) に載せる形。要素の型は char で、葉の積は from_range でも、葉の表からでも作れる。
struct PolyHash61Char {
 using T= PolyHash61::T;
 using E= char;
 static constexpr T ti() { return PolyHash61::ti(); }
 [[gnu::always_inline]] static T op(T a, T b) { return PolyHash61::op(a, b); }
 [[gnu::always_inline]] static T from_char(char c) { return PolyHash61::from_char(c); }
 // 要素の並び p[0, n) の積。h は前から、hr は後ろから (hr = sum p_i B^i)、p は B^n。
 static T from_range(const char* p, int n) {
  const std::uint64_t B= RollingHash::base();
  std::uint64_t h= 0, hr= 0, pw= 1;
  for(int i= 0; i < n; ++i) {
   const std::uint64_t c= std::uint64_t((unsigned char)p[i]);
   h= PolyHash61::add(PolyHash61::mul(h, B), c);
   hr= PolyHash61::add(hr, PolyHash61::mul(c, pw));
   pw= PolyHash61::mul(pw, B);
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
  for(int i= j * LEAF_K; i < x; ++i) h= PolyHash61::add(PolyHash61::mul(h, B), std::uint64_t((unsigned char)p[i]));
  return h;
 }
 // 末尾 t 文字を逆から読んだハッシュ hb(t)。
 [[gnu::always_inline]] static std::uint64_t hb_at(const char* p, const std::uint64_t* hb, int n, int t, std::uint64_t B) {
  const int j= t / LEAF_K;
  std::uint64_t h= hb[j];
  for(int q= j * LEAF_K; q < t; ++q) h= PolyHash61::add(PolyHash61::mul(h, B), std::uint64_t((unsigned char)p[n - 1 - q]));
  return h;
 }
 // 葉の表と積を作る。hf と hb の 2 つの列を 1 つのループで交互に伸ばす (依存の鎖を 2 本にして、掛け算を待たせない)。
 template <int CAP> static T build_leaf(const char* p, int n, LeafAux<CAP>& a) {
  const std::uint64_t B= RollingHash::base();
  std::uint64_t hf= 0, hb= 0;
  int j= 0;
  if constexpr((LEAF_K & (LEAF_K - 1)) == 0) {
   for(int i= 0; i < n; ++i) {
    if((i & (LEAF_K - 1)) == 0) a.hf[j]= hf, a.hb[j]= hb, ++j;
    hf= PolyHash61::add(PolyHash61::mul(hf, B), std::uint64_t((unsigned char)p[i]));
    hb= PolyHash61::add(PolyHash61::mul(hb, B), std::uint64_t((unsigned char)p[n - 1 - i]));
   }
  } else {
   for(int i= 0; i < n; ++i) {
    if(i % LEAF_K == 0) a.hf[j]= hf, a.hb[j]= hb, ++j;
    hf= PolyHash61::add(PolyHash61::mul(hf, B), std::uint64_t((unsigned char)p[i]));
    hb= PolyHash61::add(PolyHash61::mul(hb, B), std::uint64_t((unsigned char)p[n - 1 - i]));
   }
  }
  if(n % LEAF_K == 0) a.hf[j]= hf, a.hb[j]= hb;
  return {hf, hb, poly_hash61_internal::leaf_pow(n)};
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
   hb= PolyHash61::add(PolyHash61::mul(hb, B), std::uint64_t((unsigned char)p[k - 1 - i]));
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
   hf= PolyHash61::add(PolyHash61::mul(hf, B), std::uint64_t((unsigned char)p[k + i]));
  }
  if(m % LEAF_K == 0) ar.hf[j]= hf;
  return {{hf_at(p, a.hf, k, B), hbl, poly_hash61_internal::leaf_pow(k)}, {hf, hb_at(p, a.hb, n, m, B), poly_hash61_internal::leaf_pow(m)}};
 }
 // 葉の先頭 k 個だけの表と積 (truncate 用。n は split_leaf と形をそろえるためで、使わない)。右の半分を作らない。
 template <int CAP> static T take_leaf(const char* p, int, const LeafAux<CAP>& a, int k, LeafAux<CAP>& out) {
  const std::uint64_t hb= build_left(p, a, k, out);
  return {hf_at(p, a.hf, k, RollingHash::base()), hb, poly_hash61_internal::leaf_pow(k)};
 }
 // 葉 pa (長さ la) と葉 pb (長さ lb) をつないだ葉の表と積を作る。区切りごとに掛け算 1 回で済む。
 template <int CAP> static T glue_leaf(const char* pa, int la, const LeafAux<CAP>& aa, const char* pb, int lb, const LeafAux<CAP>& ab, LeafAux<CAP>& out) {
  const std::uint64_t B= RollingHash::base();
  const int lc= la + lb;
  const std::uint64_t ha= hf_at(pa, aa.hf, la, B), hb2= hf_at(pb, ab.hf, lb, B);
  const std::uint64_t ra= hb_at(pa, aa.hb, la, la, B), rb= hb_at(pb, ab.hb, lb, lb, B);
  for(int j= 0; j * LEAF_K <= lc; ++j) {
   const int x= j * LEAF_K;
   out.hf[j]= x <= la ? hf_at(pa, aa.hf, x, B) : PolyHash61::add(PolyHash61::mul(ha, poly_hash61_internal::leaf_pow(x - la)), hf_at(pb, ab.hf, x - la, B));
   out.hb[j]= x <= lb ? hb_at(pb, ab.hb, lb, x, B) : PolyHash61::add(PolyHash61::mul(rb, poly_hash61_internal::leaf_pow(x - lb)), hb_at(pa, aa.hb, la, x - lb, B));
  }
  return {PolyHash61::add(PolyHash61::mul(ha, poly_hash61_internal::leaf_pow(lb)), hb2), PolyHash61::add(PolyHash61::mul(rb, poly_hash61_internal::leaf_pow(la)), ra), poly_hash61_internal::leaf_pow(lc)};
 }
 // 葉の [l, r) の積。p は先頭、n は葉の長さ。
 template <int CAP> static T leaf_prod(const char* p, const LeafAux<CAP>& a, int n, int l, int r) {
  const std::uint64_t B= RollingHash::base(), pw= poly_hash61_internal::leaf_pow(r - l);
  const std::uint64_t h1= hf_at(p, a.hf, l, B), h2= hf_at(p, a.hf, r, B);
  const std::uint64_t b1= hb_at(p, a.hb, n, n - l, B), b2= hb_at(p, a.hb, n, n - r, B);
  return {PolyHash61::sub(h2, PolyHash61::mul(h1, pw)), PolyHash61::sub(b1, PolyHash61::mul(b2, pw)), pw};
 }
};
}
