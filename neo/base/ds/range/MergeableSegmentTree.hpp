#pragma once
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/ds/range/SegmentTree.hpp"
// 併合と分裂のできるセグメント木。値の範囲 [0, n) を構築のときに決め (座標圧縮は呼ぶ側)、触った所だけ節を作る。
// 木は根の番号 (int) で扱い、根 0 は空の木。根がいくつでも作れて、同じ型 MergeableSegmentTree<M> の木は節の置き場を共有する
// (木の大きさ n をそろえて使うこと)。
//   M: SegmentTree と同じモノイドの決まり (using T、static T ti()、static T op(T a, T b)) で、op は可換であること。
//      葉の値どうしの併合は static T merge_leaf(T a, T b) があればそれを使い、無ければ op を使う。個数を数える木は、
//      葉を足して節を op で作るので merge_leaf を足す (例: 葉が (個数, 色) で、足すと個数を足し、節は一番多い色を選ぶ)。
//      併合の結果は、同じ位置の葉を merge_leaf で混ぜたものになる。
//   int new_tree()                  空の木 (0)。
//   int merge(int a, int b)         b を a に併合し、a を返す。b は使えなくなる。
//   std::pair<int,int> split(int a, long long k)        値の順で先頭 k 個 (重複を数える) と残り。T が整数のとき。
//   std::pair<int,int> split_value(int a, int k)        値が k 未満と k 以上の 2 本。
//   T prod(int a, int l, int r)     範囲 [l, r) の値の積。
//   T all_prod(int a)               木 a の全体の値。
//   int kth(int a, long long k)     値の順で k 番目 (0 始まり) の位置。k 個目の要素が無ければ -1。T が整数のとき。
//   int set(int a, int i, T x)      位置 i の値を x にする。新しい根を返す。
//   int mul(int a, int i, T x)      位置 i の値を op(今の値, x) にする。新しい根を返す。
// 節は触った所だけ作る。点の更新と split は O(log n) 個の節を作り、併合は 2 本の節の数に比例する。
// 分裂を使うと、併合で使わなくなった b の節を、置き場が伸びる前に使い回す。テストケースごとに全部の木を捨てるなら reset を呼ぶ。
namespace mergeable_segment_tree_internal {
template <class M> struct Node {
 int l, r;
 typename M::T v;
};
}  // namespace mergeable_segment_tree_internal
template <class M> class MergeableSegmentTree {
 static_assert(Monoid<M>, "M にはモノイド (T, ti, op) が要る");
 static_assert(Commutative<M>, "併合する木の op は可換であること (commute を名乗る)");
 using T= typename M::T;
 using Node= mergeable_segment_tree_internal::Node<M>;
 using Pool= std::vector<Node, segment_tree_internal::Alloc<Node>>;
 // 節の置き場は型ごとに 1 本。0 番は空の節 (子も値も ti()) で、根 0 はこの節を指す。
 static inline Pool pool_= [] {
  Pool p;
  p.push_back(Node{0, 0, M::ti()});
  return p;
 }();
 static inline int free_= 0;        // 使わなくなった節の列の先頭 (次は子 l でつなぐ)。無ければ 0
 static inline bool split_= false;  // 分裂を使ったか。併合だけなら作る節は増え続けないので、要らなくなった節を書き戻す手間を省いて捨てる
 int n_= 0, sz_= 1;
 static int put(Node&& x) {
  // 置き場に余りがあれば前から順に使う (続けて作った節が並ぶ)。伸ばすことになる前に、空いた節を使う。
  if(const int a= free_; a && pool_.size() == pool_.capacity()) return free_= pool_[a].l, pool_[a]= std::move(x), a;
  pool_.push_back(std::move(x));
  return int(pool_.size() - 1);
 }
 static int new_node() { return put(Node{0, 0, M::ti()}); }
 static int new_node(int l, int r) { return put(Node{l, r, M::op(pool_[l].v, pool_[r].v)}); }
 static void release(int a) {
  if(split_) pool_[a].l= free_, free_= a;
 }
 // 葉の値どうしの併合。M が merge_leaf を持てばそれを使い、無ければ op を使う。
 static T leaf_merge(T a, T b) {
  if constexpr(requires { M::merge_leaf(a, b); }) return M::merge_leaf(a, b);
  else return M::op(a, b);
 }
 // 下りる途中で pool_ が伸びても添字は変わらないので、節の番号を持ち回る。
 int set_rec(int a, int nl, int nr, int i, T x, bool add) {
  if(!a) a= new_node();
  if(nr - nl == 1) {
   pool_[a].v= add ? leaf_merge(pool_[a].v, x) : x;
   return a;
  }
  const int m= (nl + nr) >> 1;
  const int c= i < m ? set_rec(pool_[a].l, nl, m, i, x, add) : set_rec(pool_[a].r, m, nr, i, x, add);
  if(i < m) pool_[a].l= c;
  else pool_[a].r= c;
  pool_[a].v= M::op(pool_[pool_[a].l].v, pool_[pool_[a].r].v);
  return a;
 }
 // [l, r) は空でなく、[nl, nr) と交わる。片方の子とだけ交わる間は、そちらへ下りるだけで済ませる。
 T prod_rec(int a, int nl, int nr, int l, int r) const {
  while(a && (nl < l || r < nr)) {
   const int m= (nl + nr) >> 1;
   if(r <= m) a= pool_[a].l, nr= m;
   else if(m <= l) a= pool_[a].r, nl= m;
   else return M::op(prod_rec(pool_[a].l, nl, m, l, r), prod_rec(pool_[a].r, m, nr, l, r));
  }
  return pool_[a].v;  // a が 0 なら ti()
 }
 // 2 本を同じ位置どうしで重ねる。葉は merge_leaf で混ぜ、節は子から op で作り直す。
 static int merge_rec(int a, int b, int nl, int nr) {
  if(!a) return b;
  if(!b) return a;
  if(nr - nl == 1) {
   pool_[a].v= leaf_merge(pool_[a].v, pool_[b].v), release(b);
   return a;
  }
  const int m= (nl + nr) >> 1, bl= pool_[b].l, br= pool_[b].r;
  release(b);  // 併合の間は節を作らないので、下りる前に返してよい
  const int l= merge_rec(pool_[a].l, bl, nl, m), r= merge_rec(pool_[a].r, br, m, nr);
  pool_[a].l= l, pool_[a].r= r;
  pool_[a].v= M::op(pool_[l].v, pool_[r].v);
  return a;
 }
 // 節 a の子を (l, r) に、残りを (x, y) にして分ける。空になる側は 0 にする。
 static std::pair<int, int> cut(int a, int l, int r, int x, int y) {
  if(!(l | r)) return pool_[a].l= x, pool_[a].r= y, std::pair<int, int>(0, a);
  if(!(x | y)) return {a, 0};
  pool_[a].l= l, pool_[a].r= r;
  pool_[a].v= M::op(pool_[l].v, pool_[r].v);
  return {a, new_node(x, y)};
 }
 // [nl, nr) を k で切り、[nl, k) と [k, nr) に分ける。切る所を通る道だけ節を作り直す。
 std::pair<int, int> split_value_rec(int a, int nl, int nr, int k) {
  if(!a) return {0, 0};
  if(nr <= k) return {a, 0};
  if(k <= nl) return {0, a};
  const int m= (nl + nr) >> 1;
  const auto [l1, l2]= split_value_rec(pool_[a].l, nl, m, k);
  const auto [r1, r2]= split_value_rec(pool_[a].r, m, nr, k);
  return cut(a, l1, r1, l2, r2);
 }
 // 値の順で先頭 k 個 (重複を数える) と残りに分ける。葉の個数を k と (個数 - k) に割る。
 std::pair<int, int> split_rank_rec(int a, int nl, int nr, long long k) {
  if(!a) return {0, 0};
  if(k <= 0) return {0, a};
  const long long cnt= (long long)pool_[a].v;
  if(k >= cnt) return {a, 0};
  if(nr - nl == 1) {
   const T x= pool_[a].v;
   pool_[a].v= T(k);
   const int b= new_node();
   pool_[b].v= T(x - T(k));
   return {a, b};
  }
  const int m= (nl + nr) >> 1;
  const long long lc= (long long)pool_[pool_[a].l].v;
  if(k <= lc) {
   // 切る所は左の子の中。左の木は (l1) だけ、残りは (l2, 右の子) になる。
   const int r0= pool_[a].r;
   const auto [l1, l2]= split_rank_rec(pool_[a].l, nl, m, k);
   return cut(a, l1, 0, l2, r0);
  }
  // 左の子は丸ごと左の木に入る。切る所は右の子の中。
  const auto [r1, r2]= split_rank_rec(pool_[a].r, m, nr, k - lc);
  return cut(a, pool_[a].l, r1, 0, r2);
 }
 // 木 a の中を、値の順で k 番目 (0 始まり) の葉まで下りる。呼ぶ側で 0 <= k < 木の個数を確かめておく。
 int kth_rec(int a, int nl, int nr, long long k) const {
  while(nr - nl > 1) {
   const int m= (nl + nr) >> 1;
   const long long c= (long long)pool_[pool_[a].l].v;
   if(k < c) a= pool_[a].l, nr= m;
   else k-= c, a= pool_[a].r, nl= m;
  }
  return nl;
 }
public:
 MergeableSegmentTree()= default;
 explicit MergeableSegmentTree(int n): n_(n), sz_(std::bit_ceil(unsigned(std::max(n, 1)))) {}
 int size() const { return n_; }
 // 空の木。根の番号は 0。
 static int new_tree() { return 0; }
 // この型の木を全部捨て、置き場を空にする。前に作った根の番号は使えなくなる。
 static void reset() { pool_.resize(1), free_= 0; }
 // 置き場を先に取る。作る節の数が分かっているときに呼ぶ。
 static void reserve(std::size_t n) {
  if(pool_.capacity() < n + 1) pool_.reserve(std::max(n + 1, 2 * pool_.capacity()));
 }
 int set(int a, int i, T x) {
  assert(0 <= i && i < n_);
  return set_rec(a, 0, sz_, i, x, false);
 }
 int mul(int a, int i, T x) {
  assert(0 <= i && i < n_);
  return set_rec(a, 0, sz_, i, x, true);
 }
 T get(int a, int i) const {
  assert(0 <= i && i < n_);
  int nl= 0, nr= sz_;
  while(a && nr - nl > 1) {
   const int m= (nl + nr) >> 1;
   if(i < m) a= pool_[a].l, nr= m;
   else a= pool_[a].r, nl= m;
  }
  return a ? pool_[a].v : M::ti();
 }
 T prod(int a, int l, int r) const {
  assert(0 <= l && l <= r && r <= n_);
  return l < r ? prod_rec(a, 0, sz_, l, r) : M::ti();
 }
 T all_prod(int a) const { return pool_[a].v; }
 int merge(int a, int b) { return merge_rec(a, b, 0, sz_); }
 std::pair<int, int> split_value(int a, int k) { return split_= true, split_value_rec(a, 0, sz_, k); }
 std::pair<int, int> split(int a, long long k) {
  static_assert(std::is_integral_v<T>, "split は T が整数 (個数を数える) のときだけ");
  return split_= true, split_rank_rec(a, 0, sz_, k);
 }
 int kth(int a, long long k) const {
  static_assert(std::is_integral_v<T>, "kth は T が整数 (個数を数える) のときだけ");
  if(k < 0 || k >= (long long)pool_[a].v) return -1;
  return kth_rec(a, 0, sz_, k);
 }
};
