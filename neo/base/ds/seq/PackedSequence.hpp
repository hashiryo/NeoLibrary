#pragma once
#include <algorithm>
#include <cstddef>
#include <cstring>
#include <functional>
#include <new>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"
// 葉に要素を詰めた列の木 (永続も選べる)。要素は葉にだけ入る。内側の節は左右の子、部分木の要素数、高さ、両端の葉の長さ、モノイドの積を持つ。
// 葉は 2D 個まで入り、隣り合う 2 枚の葉の長さの和は 2D 以上になる (葉が 1 枚だけの木は縛らない)。D はテンプレートの引数で選び、0 なら要素の大きさから決める。
// 均衡は AVL でとる (左右の部分木の高さの差を 1 以下に保つ)。永続のときはどの操作も道の上の節を写して新しい根を作るので、木の値を写せば版の写しになる。
// 葉を詰めると節の数が要素数の D 分の 1 ほどになり、永続で写す節が減る。AVL は回転以外で節を写さない (赤黒木は色の付け替えでも写す)。
// 構造体 M の決まりは WeightBalancedTree と同じで、モノイドは T、ti、op。M の代わりに int などの型を渡すと値を並べるだけの列になる。
// M が型 E を持つと、葉の要素の型は E、節と葉の積の型は T になる (葉に文字、節にハッシュを置く形)。そのときは M に
// static T from_range(const E*, int) (要素の並びから積を作る関数) も要る。E を持たなければ要素の型は T になる。
// M が葉の表 (template <int CAP> struct LeafAux) と、それを扱う build_leaf、leaf_prod (と任意で glue_leaf、split_leaf、take_leaf) を持つと、
// 葉は表も持ち、葉の一部の積を要素を畳まずに作る。ハッシュのモノイド monoid::PolyHash61Char が使う。持たない M は今までどおり畳む。
// 葉と節を別の配列に置き、節は子の番号 (負なら葉) と要る欄だけを持つ。
// - 同じ型の木は節と葉の置き場を共有するので、別の木どうしで切り貼りできる。置き場は伸びる配列で、1 MB 以上は 2 MB 境界に置いて huge page を
//   頼む (Linux のみ)。永続では操作のたびに節と葉を新しく作るので、全体の大きさが分かれば reserve で先に取ると、配列を作り直して写す分を省ける。
// - 永続のときは、pool_empty() が置き場の伸び (前の gc で生きていた量の 2 倍、少なくとも 2^22 を 16 byte と数えた量) を知らせ、
//   gc(版の列) が渡した版から届く節と葉に印を付けて置き場の前へ詰め、版の根を書き換える。詰める前の半分より多くが生き残ったときは、
//   次までの伸びを 4 倍に広げる。永続しないときは、split で外れた節と葉を使い回すので gc は要らない (pool_empty() は偽を返す)。
// - merge は、境目の 2 枚の葉の長さの和が 2D 以上なら join でつなぐ (片方が短くても、もう片方が長ければよい)。
//   和が 2D に届かないときだけ、2 枚を外して 1 枚にまとめる。まとめた葉はどちらよりも長いので、隣との和は 2D 以上のまま。
//   split は葉で割って道を join で組み直す。join のたびに境目の 2 枚の和が 2D に届くかを見て (節の 2 bit の旗で O(1))、
//   届かなければ 1 枚にまとめる。割った葉のすぐ上で直すので、木の根から降り直すより小さい。
//   truncate は先頭の k 個だけを組む (切った側は組まない) ので、split で片側を捨てるより速い。切った葉の手前の 2 枚が短ければ、
//   そこも 1 枚にまとめる。
// - ハッシュのモノイド (monoid::PolyHash61 など) を載せると、区間の積が部分列のハッシュになる。equal、lcp、compare はその積を比べる口で、
//   2 つの区間の equal と lcp は区間の積の二分探索、lcp_descent は同じ木の 2 つの区間を直接降りる (永続のときだけ)。
//   木 (版) どうしの lcp と compare は、2 本の根を同時に降り、共有している節をハッシュごとに飛ばす。
//   lcp と lcp_descent は、まず両方の区間が最後まで一致するかを 1 回の積で見る (長い一致をすぐ返す)。lcp の二分探索は、短い長さ
//   (葉の容量ほど) なら積を作らずに要素を直接比べる (E が char なら memcmp)。
namespace packed_sequence_internal {
// モノイドの判定は neo/base/core/algebra/concepts.hpp (Monoid)。
// 値の型は ValueOf から取る。
// 葉の要素の型。M が型 E を持てばその E、持たなければ値の型 (M 自身か T) になる。
template <class M, class= void> struct element_of {
 using type= typename ValueOf<M>::type;
};
template <class M>
struct element_of<M, std::void_t<typename M::E>> {
 using type= typename M::E;
};
// 要素の型が値の型と違うとき、葉の積を作る関数 M::from_range(const E*, int) があるか。
template <class M, class E, class= void> struct has_from_range: std::false_type {};
template <class M, class E>
struct has_from_range<M, E, std::void_t<decltype(M::from_range(std::declval<const E*>(), std::declval<int>()))>>: std::true_type {};
// ハッシュの値の型 T が同じハッシュを表すかの判定。M が static bool same(T, T) を持てばそれを使い、
// 持たなければ T の == を使う (ハッシュのモノイドの値は == を持たないことがあるため)。
template <class M, class T, class= void> struct same_hash {
 [[gnu::always_inline]] static bool call(const T& a, const T& b) { return a == b; }
};
template <class M, class T>
struct same_hash<M, T, std::void_t<decltype(M::same(std::declval<T>(), std::declval<T>()))>> {
 [[gnu::always_inline]] static bool call(const T& a, const T& b) { return M::same(a, b); }
};
// 葉の表 (任意)。M が template <int CAP> struct LeafAux を持つと、葉にその表を置いて、葉の一部の積を
// 要素を畳まずに作れる。そのときは次の 2 つの関数も要る。
//   template <int CAP> static T build_leaf(const E* p, int n, LeafAux<CAP>& aux);                    // 葉の積も作る
//   template <int CAP> static T leaf_prod(const E* p, const LeafAux<CAP>& aux, int n, int l, int r);  // 葉の [l, r) の積
// 葉の表を持つ M は、2 つの葉をつないだ表を作る glue_leaf (任意) も持てる。持てば merge の境目の葉をまとめるのが速い。
//   template <int CAP> static T glue_leaf(const E* a, int na, const LeafAux<CAP>& aa, const E* b, int nb, const LeafAux<CAP>& ab, LeafAux<CAP>& out);
template <class M, int CAP, class= void> struct leaf_aux {
 static constexpr bool has= false;
 struct type {};
};
template <class M, int CAP>
struct leaf_aux<M, CAP, std::void_t<typename M::template LeafAux<CAP>>> {
 static constexpr bool has= true;
 using type= typename M::template LeafAux<CAP>;
};
// 葉の表を持つ M が、葉を 2 つに割った表を作る関数 split_leaf を持つか (任意。あれば split の葉の割り方が速い)。
//   template <int CAP> static std::pair<T, T> split_leaf(const E* p, int n, const LeafAux<CAP>& from, int k, LeafAux<CAP>& lo, LeafAux<CAP>& hi);
template <class M, class E, int CAP, class= void> struct has_split_leaf: std::false_type {};
template <class M, class E, int CAP>
struct has_split_leaf<M, E, CAP, std::void_t<decltype(M::template split_leaf<CAP>(std::declval<const E*>(), std::declval<int>(), std::declval<const typename M::template LeafAux<CAP>&>(), std::declval<int>(), std::declval<typename M::template LeafAux<CAP>&>(), std::declval<typename M::template LeafAux<CAP>&>()))>>: std::true_type {};
// 葉の先頭 k 個だけの表を作る関数 take_leaf を持つか (任意。あれば truncate の葉の切り方が速い)。
//   template <int CAP> static T take_leaf(const E* p, int n, const LeafAux<CAP>& from, int k, LeafAux<CAP>& out);
template <class M, class E, int CAP, class= void> struct has_take_leaf: std::false_type {};
template <class M, class E, int CAP>
struct has_take_leaf<M, E, CAP, std::void_t<decltype(M::template take_leaf<CAP>(std::declval<const E*>(), std::declval<int>(), std::declval<const typename M::template LeafAux<CAP>&>(), std::declval<int>(), std::declval<typename M::template LeafAux<CAP>&>()))>>: std::true_type {};
// 葉の表を持つ M が、2 つの葉をつないだ表を作る関数 glue_leaf も持つか (任意。あれば glue が速い)。
template <class M, class E, int CAP, class= void> struct has_glue_leaf: std::false_type {};
template <class M, class E, int CAP>
struct has_glue_leaf<M, E, CAP, std::void_t<decltype(M::template glue_leaf<CAP>(std::declval<const E*>(), std::declval<int>(), std::declval<const typename M::template LeafAux<CAP>&>(), std::declval<const E*>(), std::declval<int>(), std::declval<const typename M::template LeafAux<CAP>&>(), std::declval<typename M::template LeafAux<CAP>&>()))>>: std::true_type {};
}  // namespace packed_sequence_internal
template <class M, bool PERSIST= false, int D= 0> class PackedSequence {
 using T= typename ValueOf<M>::type;
 static constexpr bool MO= Monoid<M>;
 using S= std::conditional_t<MO, T, char>;
 static constexpr bool SPLIT_ELEM= MO && !std::is_same_v<typename packed_sequence_internal::element_of<M>::type, T>;
 using E= typename packed_sequence_internal::element_of<M>::type;
 static_assert(!SPLIT_ELEM || packed_sequence_internal::has_from_range<M, E>::value,
               "葉の要素の型 E が値の型 T と違うときは、モノイドに static T from_range(const E*, int) が要る");
 // DD は葉の長さの目安 (隣り合う 2 枚の葉の和の下限は 2DD)、CAP = 2DD は葉の容量。D = 0 なら葉が 64 byte ほどになるように決める。
 static constexpr int DD= D > 0 ? D : std::clamp<int>(64 / int(sizeof(E)), 1, 32);
 static constexpr int CAP= 2 * DD;
 using L8= std::conditional_t<(CAP < 256), unsigned char, unsigned short>;
 static_assert(D >= 0, "葉の大きさ D は 0 (自動) か正");
 static_assert(CAP >= 2, "葉の容量は 2 以上");
 static_assert(CAP <= 65535, "葉の長さは 16 bit に収める");
 // AUX は M が葉の表を持つか。持てば葉に表 (Aux) を置き、一部の積を表から作る。
 static constexpr bool AUX= MO && packed_sequence_internal::leaf_aux<M, CAP>::has;
 using Aux= typename packed_sequence_internal::leaf_aux<M, CAP>::type;
 struct Node {
  int ch[2];        // 正なら内側の節、負なら葉 (葉は -ch 番)
  unsigned sz;      // 部分木の要素数
  L8 fr, bk;        // 部分木の左端と右端の葉の長さ
  unsigned char h;  // 高さ (葉は 0、空は -1)
  unsigned char bad;  // 1: 先頭の 2 枚の葉の和が 2D 未満、2: 末尾の 2 枚の和が 2D 未満 (葉は 0)
  S sum;            // 部分木の積
  Node() {}  // 作るたびに要る欄を書くので、0 埋めをしない
 };
 struct Leaf {
  E a[CAP];      // 要素
  L8 len;        // 入っている要素数
  Aux aux;       // M の葉の表 (M が持たなければ空)
  S sum;         // 葉の積
  Leaf() {}  // 作るたびに要る欄を書くので、0 埋めをしない
 };
 template <class U> using Vec= std::vector<U, alloc_internal::Alloc<U>>;
 static inline Vec<Node> nd= Vec<Node>(1);  // 0 は空の木
 static inline Vec<Leaf> lf= Vec<Leaf>(1);
 static inline std::vector<int> free_nd, free_lf;
 // 置き場の量を 16 byte を 1 として数える。葉は要素の配列を持つので、大きさの比で数える。
 static constexpr std::size_t NODE_UNITS= (sizeof(Node) + 15) / 16, LEAF_UNITS= (sizeof(Leaf) + 15) / 16;
 static inline std::size_t gc_at= std::size_t(1) << 22;
 [[gnu::always_inline]] static unsigned isz(int i) { return i > 0 ? nd[i].sz : i < 0 ? lf[-i].len : 0; }
 [[gnu::always_inline]] static int ih(int i) { return i > 0 ? nd[i].h : (i < 0 ? 0 : -1); }
 [[gnu::always_inline]] static T isum(int i) {
  if constexpr(MO) return i > 0 ? T(nd[i].sum) : T(lf[-i].sum);
  else return T();
 }
 [[gnu::always_inline]] static unsigned ifr(int i) { return i > 0 ? nd[i].fr : (i < 0 ? lf[-i].len : 0); }
 [[gnu::always_inline]] static unsigned ibk(int i) { return i > 0 ? nd[i].bk : (i < 0 ? lf[-i].len : 0); }
 // 先頭 (末尾) の 2 枚の葉の長さの和が 2D 未満か。葉が 1 枚だけの部分木では偽。
 [[gnu::always_inline]] static bool ifr_bad(int i) { return i > 0 && (nd[i].bad & 1); }
 [[gnu::always_inline]] static bool ibk_bad(int i) { return i > 0 && (nd[i].bad & 2); }
 // 葉の要素の並びから積を作る。要素の型が値の型と違うときは M::from_range を使う。
 [[gnu::always_inline]] static T fold_arr(const E* p, int n) {
  if constexpr(!MO) return T();
  else if constexpr(SPLIT_ELEM) return M::from_range(p, n);
  else {
   T s= M::ti();
   for(int i= 0; i < n; ++i) s= M::op(s, p[i]);
   return s;
  }
 }
 // 葉 x の積を作る。M が葉の表を持てば、表も一緒に作る。
 [[gnu::always_inline]] static T leaf_build(Leaf& x, int n) {
  if constexpr(AUX) return M::template build_leaf<CAP>(x.a, n, x.aux);
  else return fold_arr(x.a, n);
 }
 // 葉 i の [l, r) の積。
 [[gnu::always_inline]] static T leaf_range(int i, int l, int r) {
  if constexpr(AUX) return M::template leaf_prod<CAP>(lf[i].a, lf[i].aux, lf[i].len, l, r);
  else return fold_arr(lf[i].a + l, r - l);
 }
 // 葉の要素 a と b が同じか。要素の型が値の型と同じハッシュのときは、ハッシュの比べ方にそろえる。
 [[gnu::always_inline]] static bool same_elem(const E& a, const E& b) {
  if constexpr(SPLIT_ELEM) return a == b;
  else return packed_sequence_internal::same_hash<M, T>::call(a, b);
 }
 static int new_leaf() {
  if constexpr(!PERSIST)
   if(!free_lf.empty()) {
    const int i= free_lf.back();
    free_lf.pop_back();
    return i;
   }
  lf.emplace_back();
  return int(lf.size() - 1);
 }
 static int new_node() {
  if constexpr(!PERSIST)
   if(!free_nd.empty()) {
    const int i= free_nd.back();
    free_nd.pop_back();
    return i;
   }
  nd.emplace_back();
  return int(nd.size() - 1);
 }
 static int copy_node(int i) {
  const int j= new_node();
  nd[j]= nd[i];
  return j;
 }
 [[gnu::always_inline]] static int own(int i) {
  if constexpr(PERSIST) return copy_node(i);
  else return i;
 }
 static void release(int c) {
  if constexpr(!PERSIST) {
   if(c > 0) free_nd.push_back(c);
   else if(c < 0) free_lf.push_back(-c);
  }
 }
 // 部分木 i の節と葉を使い回せるように戻す。永続しないときだけ意味がある。
 static void free_tree(int i) {
  if constexpr(!PERSIST) {
   if(i > 0) free_tree(nd[i].ch[0]), free_tree(nd[i].ch[1]), free_nd.push_back(i);
   else if(i < 0) free_lf.push_back(-i);
  }
 }
 // 要素の列 p[0, len) から葉を作る。len は 1 以上 CAP 以下。
 static int make_leaf(const E* p, int len) {
  const int i= new_leaf();
  Leaf& x= lf[i];
  std::copy(p, p + len, x.a);
  x.len= (L8)len;
  if constexpr(MO) x.sum= leaf_build(x, len);
  return -i;
 }
 static int make_leaf1(const E& v) {
  const int i= new_leaf();
  Leaf& x= lf[i];
  x.a[0]= v, x.len= 1;
  if constexpr(MO) x.sum= leaf_build(x, 1);
  return -i;
 }
 [[gnu::always_inline]] static void update(int i) {
  const int l= nd[i].ch[0], r= nd[i].ch[1];
  nd[i].sz= isz(l) + isz(r);
  nd[i].h= (unsigned char)(1 + std::max(ih(l), ih(r)));
  nd[i].fr= (L8)ifr(l), nd[i].bk= (L8)ibk(r);
  // 先頭の 2 枚が左の子の中にあるならその旗、左の子が葉なら (左の葉, 右の子の先頭) の和で決める。末尾も同じ。
  const bool fb= l > 0 ? (nd[l].bad & 1) : ifr(l) + ifr(r) < CAP;
  const bool bb= r > 0 ? (nd[r].bad & 2) : ibk(l) + ibk(r) < CAP;
  nd[i].bad= (unsigned char)(fb | bb << 1);
  if constexpr(MO) nd[i].sum= M::op(isum(l), isum(r));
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
 // 高さの差が 2 になった節 i (自分が持っている) を回転で直す。子は写してから触る。
 static int rebalance(int i) {
  const int l= nd[i].ch[0], r= nd[i].ch[1];
  const int hl= ih(l), hr= ih(r);
  if(hl > hr + 1) {
   int nl= own(l);
   if(ih(nd[l].ch[0]) < ih(nd[l].ch[1])) {  // 左の子の右が高い: 二重回転
    int nr= nd[l].ch[1];
    if constexpr(PERSIST) nr= copy_node(nr);
    nl= rot_left(nl, nr);
    nd[i].ch[0]= nl, update(i);
   }
   return rot_right(i, nl);
  }
  if(hr > hl + 1) {
   int nr= own(r);
   if(ih(nd[r].ch[1]) < ih(nd[r].ch[0])) {  // 右の子の左が高い: 二重回転
    int nl= nd[r].ch[0];
    if constexpr(PERSIST) nl= copy_node(nl);
    nr= rot_right(nr, nl);
    nd[i].ch[1]= nr, update(i);
   }
   return rot_left(i, nr);
  }
  return i;
 }
 // 2 つの木を高さがそろうまで重い方の背を下りてつなぐ。どちらも空でないこと。
 static int join(int a, int b) {
  if(!a) return b;
  if(!b) return a;
  const int ha= ih(a), hb= ih(b);
  if(ha > hb + 1) {
   int na= a;
   if constexpr(PERSIST) na= copy_node(a);
   nd[na].ch[1]= join(nd[a].ch[1], b);
   update(na);
   return rebalance(na);
  }
  if(hb > ha + 1) {
   int nb= b;
   if constexpr(PERSIST) nb= copy_node(b);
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
   const int l= nd[i].ch[0];
   release(i);
   return l;
  }
  const int nr= pop_last(r, out);
  int ni= i;
  if constexpr(PERSIST) ni= copy_node(i);
  nd[ni].ch[1]= nr;
  update(ni);
  return rebalance(ni);
 }
 // 木 i の先頭の 2 枚の葉を 1 枚にまとめて返す (和が 2D 未満のとき呼ぶ)。i は 2 枚以上の葉を持つ。
 static int glue_first2(int i) {
  int ni= i;
  if constexpr(PERSIST) ni= copy_node(i);
  const int l= nd[ni].ch[0];
  if(l < 0) {
   int w;
   const int nr= pop_first(nd[ni].ch[1], w);
   const int z= glue(l, w);
   if(!nr) {
    release(ni);
    return z;
   }
   nd[ni].ch[0]= z, nd[ni].ch[1]= nr;
  } else nd[ni].ch[0]= glue_first2(l);
  update(ni);
  return rebalance(ni);
 }
 // 木 i の末尾の 2 枚の葉を 1 枚にまとめて返す。i は 2 枚以上の葉を持つ。
 static int glue_last2(int i) {
  int ni= i;
  if constexpr(PERSIST) ni= copy_node(i);
  const int r= nd[ni].ch[1];
  if(r < 0) {
   int w;
   const int nl= pop_last(nd[ni].ch[0], w);
   const int z= glue(w, r);
   if(!nl) {
    release(ni);
    return z;
   }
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
   const int r= nd[i].ch[1];
   release(i);
   return r;
  }
  const int nl= pop_first(l, out);
  int ni= i;
  if constexpr(PERSIST) ni= copy_node(i);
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
  if constexpr(MO) {
   if constexpr(AUX && packed_sequence_internal::has_glue_leaf<M, E, CAP>::value)
    Z.sum= M::template glue_leaf<CAP>(lf[xi].a, lx, lf[xi].aux, lf[yi].a, ly, lf[yi].aux, Z.aux);
   else if constexpr(AUX) Z.sum= leaf_build(Z, tot);
   else Z.sum= M::op(isum(x), isum(y));
  }
  release(x), release(y);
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
  if(ih(a) >= ih(b)) {
   int na= a;
   if constexpr(PERSIST) na= copy_node(a);
   nd[na].ch[1]= merge_seam(nd[a].ch[1], b);
   update(na);
   return rebalance(na);
  }
  int nb= b;
  if constexpr(PERSIST) nb= copy_node(b);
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
   if constexpr(MO) {
    if constexpr(AUX && packed_sequence_internal::has_split_leaf<M, E, CAP>::value) {
     auto [sa, sb]= M::template split_leaf<CAP>(lf[xi].a, len, lf[xi].aux, (int)k, A.aux, B.aux);
     A.sum= sa, B.sum= sb;
    } else A.sum= leaf_build(A, k), B.sum= leaf_build(B, len - k);
   }
   release(i);
   return {-ai, -bi};
  }
  const int l= nd[i].ch[0], r= nd[i].ch[1];
  const unsigned ls= isz(l);
  if(k < ls) {
   release(i);
   auto [a, b]= split_(l, k);
   int rb= join(b, r);
   // 割った所の隣り合う 2 枚の和が 2D に届かなければ 1 枚にまとめる。左の結果の末尾は下で確かめてある。
   if(ifr_bad(rb)) rb= glue_first2(rb);
   return {a, rb};
  }
  if(k > ls) {
   release(i);
   auto [a, b]= split_(r, k - ls);
   int la= join(l, a);
   if(ibk_bad(la)) la= glue_last2(la);
   return {la, b};
  }
  release(i);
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
   if constexpr(MO) {
    if constexpr(AUX && packed_sequence_internal::has_take_leaf<M, E, CAP>::value) A.sum= M::template take_leaf<CAP>(lf[xi].a, lf[xi].len, lf[xi].aux, (int)k, A.aux);
    else A.sum= leaf_build(A, k);
   }
   release(i);
   return -ai;
  }
  const int l= nd[i].ch[0], r= nd[i].ch[1];
  const unsigned ls= isz(l);
  if(k < ls) {
   release(i);
   free_tree(r);
   return take_(l, k);
  }
  if(k == ls) {
   release(i);
   free_tree(r);
   return l;
  }
  release(i);
  int t= take_(r, k - ls);
  int res= join(l, t);
  // 切った葉の手前の 2 枚の和が 2D に届かなければ 1 枚にまとめる。
  if(ibk_bad(res)) res= glue_last2(res);
  return res;
 }
 [[gnu::always_inline]] static E get_(int i, unsigned k) {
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
 static int set_(int i, unsigned k, const E& v) {
  if(i < 0) {
   int xi= -i;
   if constexpr(PERSIST) {
    const int ni= new_leaf();
    lf[ni]= lf[xi];
    xi= ni;
   }
   lf[xi].a[k]= v;
   if constexpr(MO) lf[xi].sum= leaf_build(lf[xi], lf[xi].len);
   return -xi;
  }
  int ni= i;
  if constexpr(PERSIST) ni= copy_node(i);
  const int l= nd[ni].ch[0];
  const unsigned ls= isz(l);
  if(k < ls) nd[ni].ch[0]= set_(l, k, v);
  else nd[ni].ch[1]= set_(nd[ni].ch[1], k - ls, v);
  update(ni);
  return ni;
 }
 template <class F> static int mul_(int i, unsigned k, const F& f) {
  if(i < 0) {
   int xi= -i;
   if constexpr(PERSIST) {
    const int ni= new_leaf();
    lf[ni]= lf[xi];
    xi= ni;
   }
   lf[xi].a[k]= f(lf[xi].a[k]);
   if constexpr(MO) lf[xi].sum= leaf_build(lf[xi], lf[xi].len);
   return -xi;
  }
  int ni= i;
  if constexpr(PERSIST) ni= copy_node(i);
  const int l= nd[ni].ch[0];
  const unsigned ls= isz(l);
  if(k < ls) nd[ni].ch[0]= mul_(l, k, f);
  else nd[ni].ch[1]= mul_(nd[ni].ch[1], k - ls, f);
  update(ni);
  return ni;
 }
 static T prod_(int i, unsigned l, unsigned r) {
  if(l >= r) return M::ti();
  if(i < 0) return leaf_range(-i, (int)l, (int)r);
  const int a= nd[i].ch[0], b= nd[i].ch[1];
  const unsigned asz= isz(a);
  if(l == 0 && r == isz(i)) return isum(i);
  if(r <= asz) return prod_(a, l, r);
  if(asz <= l) return prod_(b, l - asz, r - asz);
  return M::op(prod_(a, l, asz), prod_(b, 0, r - asz));
 }
 // 部分木 i の先頭 m 個の積。
 static T prefix_(int i, unsigned m) {
  if(m == 0) return M::ti();
  if(i < 0) return leaf_range(-i, 0, (int)m);
  const int l= nd[i].ch[0];
  const unsigned ls= isz(l);
  if(m <= ls) return prefix_(l, m);
  return M::op(isum(l), prefix_(nd[i].ch[1], m - ls));
 }
 // 同じ木の [a, a + m) と [b, b + m) が要素で等しいか。m が葉の大きさほど (小さい) とき用。
 // 葉を 1 つずつ進めて、葉の中は要素で直接比べる (E が char なら memcmp)。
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
   if constexpr(SPLIT_ELEM && std::is_same_v<E, char>) {
    if(std::memcmp(X.a + px, Y.a + py, q) != 0) return false;
   } else {
    for(unsigned t= 0; t < q; ++t)
     if(!same_elem(X.a[px + t], Y.a[py + t])) return false;
   }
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
   if constexpr(SPLIT_ELEM && std::is_same_v<E, char>) {
    if(std::memcmp(A.a + oa, B.a + ob, m) == 0) return int(m);
    unsigned t= 0;
    while(A.a[oa + t] == B.a[ob + t]) ++t;
    return int(t);
   } else {
    for(unsigned t= 0; t < m; ++t)
     if(!same_elem(A.a[oa + t], B.a[ob + t])) return int(t);
    return int(m);
   }
  }
  if(ca > 0 && cb > 0 && oa == 0 && ob == 0) {
   if(m == isz(ca) && m == isz(cb)) {
    if(packed_sequence_internal::same_hash<M, T>::call(isum(ca), isum(cb))) return int(m);
   } else if(m == isz(ca)) {
    if(packed_sequence_internal::same_hash<M, T>::call(isum(ca), prefix_(cb, m))) return int(m);
   } else if(m == isz(cb)) {
    if(packed_sequence_internal::same_hash<M, T>::call(prefix_(ca, m), isum(cb))) return int(m);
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
    if(packed_sequence_internal::same_hash<M, T>::call(isum(li), isum(lj))) return si + lcp_pair(nd[i].ch[1], nd[j].ch[1]);
    const int k= lcp_pair(li, lj);
    if(k < si) return k;
    return si + lcp_pair(nd[i].ch[1], nd[j].ch[1]);
   }
  }
  const int lim= int(std::min(isz(i), isz(j)));
  auto eq= [&](int m) { return packed_sequence_internal::same_hash<M, T>::call(prefix_(i, (unsigned)m), prefix_(j, (unsigned)m)); };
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
   if constexpr(MO) x.sum= leaf_build(x, st[j + 1] - st[j]);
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
 static void dump_(int i, std::vector<E>& out) {
  if(i < 0) {
   const int xi= -i;
   out.insert(out.end(), lf[xi].a, lf[xi].a + lf[xi].len);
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
  free_nd.clear(), free_lf.clear();
  for(int* r: roots) *r= remap(*r);
  const std::size_t live= nd.size() * NODE_UNITS + lf.size() * LEAF_UNITS;
  gc_at= std::max<std::size_t>(std::size_t(1) << 22, (2 * live > before ? 4 : 2) * live);
 }
 int root= 0;
 static PackedSequence of(int rt) {
  PackedSequence s;
  s.root= rt;
  return s;
 }
public:
 PackedSequence()= default;
 explicit PackedSequence(int n, const E& v= E()) {
  if(n > 0) root= build_leaves([&](int) { return v; }, n);
 }
 PackedSequence(const std::vector<E>& v) {
  if(!v.empty()) root= build_leaves([&](int i) { return v[i]; }, (int)v.size());
 }
 template <class It, std::enable_if_t<!std::is_integral_v<It>, int> = 0> PackedSequence(It bg, It ed) {
  const std::vector<E> v(bg, ed);
  if(!v.empty()) root= build_leaves([&](int i) { return v[i]; }, (int)v.size());
 }
 // 節と葉の置き場を先に取る (配列を作り直して写す分を省く)。
 static void reserve(std::size_t nodes, std::size_t leaves) { nd.reserve(nodes), lf.reserve(leaves); }
 int size() const { return int(isz(root)); }
 bool empty() const { return !root; }
 void clear() { root= 0; }
 std::pair<PackedSequence, PackedSequence> split(int k) const {
  if(k <= 0) return {PackedSequence(), of(root)};
  if(k >= size()) return {of(root), PackedSequence()};
  const auto [l, r]= split_(root, (unsigned)k);
  return {of(l), of(r)};
 }
 std::tuple<PackedSequence, PackedSequence, PackedSequence> split3(int a, int b) const {
  const auto [tmp, r]= split(b);
  const auto [l, c]= tmp.split(a);
  return {l, c, r};
 }
 // 先頭の k 個だけ残す (k が今の大きさ以上なら何もしない)。切って捨てる側は組まない。
 void truncate(int k) {
  if(k <= 0) {
   root= 0;
   return;
  }
  if(k >= size()) return;
  root= take_(root, (unsigned)k);
 }
 PackedSequence& operator+=(const PackedSequence& rhs) { return root= merge(root, rhs.root), *this; }
 PackedSequence operator+(const PackedSequence& rhs) const { return of(merge(root, rhs.root)); }
 void insert(int k, const E& v) {
  const auto [l, r]= split(k);
  root= merge(merge(l.root, make_leaf1(v)), r.root);
 }
 void push_back(const E& v) { root= merge(root, make_leaf1(v)); }
 void push_front(const E& v) { root= merge(make_leaf1(v), root); }
 E erase(int k) {
  const auto [l, tmp]= split(k);
  const auto [t, r]= tmp.split(1);
  const E v= get_(t.root, 0);
  release(t.root);
  root= merge(l.root, r.root);
  return v;
 }
 E pop_back() { return erase(size() - 1); }
 E pop_front() { return erase(0); }
 E get(int k) const { return get_(root, (unsigned)k); }
 E operator[](int k) const { return get_(root, (unsigned)k); }
 void set(int k, const E& v) { root= set_(root, (unsigned)k, v); }
 // k 番目を op(今の値, v) にする。葉の要素の型がモノイドの値の型と同じときだけ。
 void mul(int k, const T& v) {
  static_assert(MO, "mul はモノイドがあるときだけ");
  static_assert(!SPLIT_ELEM, "mul は葉の要素の型がモノイドの値の型と同じときだけ");
  root= mul_(root, (unsigned)k, [&](const E& x) { return M::op(x, v); });
 }
 T prod(int l, int r) const {
  static_assert(MO, "prod はモノイドがあるときだけ");
  if(l >= r) return M::ti();
  return prod_(root, (unsigned)l, (unsigned)r);
 }
 T all_prod() const {
  static_assert(MO, "all_prod はモノイドがあるときだけ");
  return root ? isum(root) : M::ti();
 }
 std::vector<E> dump() const {
  std::vector<E> out;
  out.reserve(size());
  if(root) dump_(root, out);
  return out;
 }
 // 永続のとき、置き場が前の gc のあとに生きていた量の 2 倍 (半分より多くが生き残ったときは 4 倍、少なくとも 2^22 を 16 byte と
 // 数えた量) まで伸びたら真。
 static bool pool_empty() { return PERSIST && nd.size() * NODE_UNITS + lf.size() * LEAF_UNITS >= gc_at; }
 // 渡した版から届く節と葉だけを残して置き場を詰める。渡さなかった木は使えなくなる。
 static void gc(std::vector<PackedSequence>& vs) {
  std::vector<int*> rs;
  rs.reserve(vs.size());
  for(auto& v: vs) rs.push_back(&v.root);
  gc_roots(rs);
 }
 template <class... Ps> static void gc(PackedSequence& v, Ps&... vs) {
  std::vector<int*> rs{&v.root, &vs.root...};
  gc_roots(rs);
 }
 // ハッシュのモノイドを載せたときの比べる口。ハッシュの値が同じかを M::same(T, T) か T の == で見る。
 // s[a, a + len) と s[b, b + len) が等しいか。
 bool equal(int a, int b, int len) const {
  static_assert(MO, "equal はモノイドがあるときだけ");
  if(len == 0) return true;
  return packed_sequence_internal::same_hash<M, T>::call(prod(a, a + len), prod(b, b + len));
 }
 // s[l1, r1) と s[l2, r2) が等しいか。
 bool equal(int l1, int r1, int l2, int r2) const {
  return r1 - l1 == r2 - l2 && equal(l1, l2, r1 - l1);
 }
 // 2 つの木 (版) が等しいか。根の積を比べるので O(1)。
 bool equal(const PackedSequence& o) const {
  static_assert(MO, "equal はモノイドがあるときだけ");
  return root == o.root || (size() == o.size() && packed_sequence_internal::same_hash<M, T>::call(all_prod(), o.all_prod()));
 }
 // s[a, n) と s[b, n) の最長共通接頭辞の長さ。長さを倍にして範囲を絞ってから二分探索する (O(log^2 n))。
 int lcp(int a, int b) const { return lcp(a, size(), b, size()); }
 // s[l1, r1) と s[l2, r2) の最長共通接頭辞の長さ。O(log^2 n)。
 int lcp(int l1, int r1, int l2, int r2) const {
  static_assert(MO, "lcp はモノイドがあるときだけ");
  const int lim= std::min(r1 - l1, r2 - l2);
  if(lim <= 0) return 0;
  if(l1 == l2) return lim;
  auto eq= [&](int m) {
   if(m <= CAP) return eq_walk(root, (unsigned)l1, (unsigned)l2, (unsigned)m);
   return packed_sequence_internal::same_hash<M, T>::call(prod(l1, l1 + m), prod(l2, l2 + m));
  };
  if(lim <= CAP ? eq_walk(root, (unsigned)l1, (unsigned)l2, (unsigned)lim)
                : packed_sequence_internal::same_hash<M, T>::call(prod(l1, l1 + lim), prod(l2, l2 + lim)))
   return lim;
  int ok= 0, ng= lim + 1;
  for(long long m= 1; m <= lim; m*= 2) {
   if(!eq((int)m)) {
    ng= (int)m;
    break;
   }
   ok= (int)m;
  }
  while(ng - ok > 1) {
   const int m= (ok + ng) / 2;
   (eq(m) ? ok : ng)= m;
  }
  return ok;
 }
 // s[l1, r1) と s[l2, r2) の最長共通接頭辞の長さを、同じ木の 2 つの区間を直接降りて求める。
 // 区間を切り出さないので節を写さず、先頭がそろった節はハッシュごとに飛ばす。永続のときだけ。
 int lcp_descent(int l1, int r1, int l2, int r2) const {
  static_assert(MO, "lcp_descent はモノイドがあるときだけ");
  static_assert(PERSIST, "lcp_descent は永続のときだけ");
  const int lim= std::min(r1 - l1, r2 - l2);
  if(lim <= 0 || l1 == l2) return std::max(lim, 0);
  if(packed_sequence_internal::same_hash<M, T>::call(prod(l1, l1 + lim), prod(l2, l2 + lim))) return lim;
  return std::min(lcp_same(root, (unsigned)l1, (unsigned)r1, (unsigned)l2, (unsigned)r2), lim);
 }
 // 2 つの木 (版) の最長共通接頭辞の長さ。2 本の根を同時に降り、共有している節は一度に飛ばす。
 // 先に短い方の長さまでが一致するかを 1 回の積で見る (長い一致をすぐ返す)。
 int lcp(const PackedSequence& o) const {
  static_assert(MO, "lcp はモノイドがあるときだけ");
  if(root == o.root) return size();
  const int lim= std::min(size(), o.size());
  if(lim <= 0) return 0;
  if(packed_sequence_internal::same_hash<M, T>::call(prod(0, lim), o.prod(0, lim))) return lim;
  return lcp_pair(root, o.root);
 }
 // s[l1, r1) と s[l2, r2) の辞書順の大小。前が小さければ負、等しければ 0、大きければ正。
 // lt は 1 要素の値の大小で、既定は std::less<E>。ハッシュのモノイドでは h を比べる関数を渡す。
 template <class Lt= std::less<E>> int compare(int l1, int r1, int l2, int r2, Lt lt= {}) const {
  const int n1= r1 - l1, n2= r2 - l2, m= std::min(n1, n2);
  const int k= lcp(l1, r1, l2, r2);
  if(k == m) return (n1 > n2) - (n1 < n2);
  return lt(get_(root, (unsigned)(l1 + k)), get_(root, (unsigned)(l2 + k))) ? -1 : 1;
 }
 // 2 つの木 (版) の辞書順の大小。lcp のあとの 1 要素は、それぞれの木から取る。
 template <class Lt= std::less<E>> int compare(const PackedSequence& o, Lt lt= {}) const {
  const int n1= size(), n2= o.size(), m= std::min(n1, n2);
  const int k= lcp(o);
  if(k == m) return (n1 > n2) - (n1 < n2);
  return lt(get_(root, (unsigned)k), get_(o.root, (unsigned)k)) ? -1 : 1;
 }
};
