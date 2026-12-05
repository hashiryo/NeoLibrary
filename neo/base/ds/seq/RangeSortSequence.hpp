#pragma once
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <set>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"
// 区間をキーで並べ替えられる列。
// 要素にキーとモノイドの元を持たせ、[l, r) をキーの昇順か降順に並べ替える問いと、区間の積を答える問いと、1 点を (キー, 値) で置き換える問いを扱う。
// 構造体 M の決まりは SegmentTree と同じで、モノイドは T、ti、op。
// 可換でないモノイドは、塊ごとに葉の番号の昇順と降順の両方の積を持つ (M に using commute = void を書くと省く)。
// キーの型は K (既定は long long) で、比べられる型なら何でもよい。
// - 列を「キーが昇順か降順に並んだ塊」に分けて位置の集合で持ち、塊ごとに、キーを葉の番号にした動的セグメント木を持つ。
//   塊の木の根はいつも葉の全体 [0, u) を張る。
//   塊を割るときは、右側の根を同じ範囲の新しい節にして、部分木を分け合う。
//   こうしておくと、2 つの塊の併合は両方の根が同じ範囲から始まるので、子をたどるだけでよい。
//   併合は重なった節の片方を捨てながら進む。
//   節が増えるのは 1 点の置き換えと塊を割るときだけで、どちらも木の深さの分しか作らないので、落とす節の総数は作った節の総数以下になり、併合の総費用は (要素の数 + 問いの数) log u で抑えられる。
// - 位置のセグメント木には、塊の左端の位置にだけその塊の積 (降順の塊は降順の積) を置く。
//   区間の積は、両端で塊を割ってから位置のセグメント木を引くので、塊の内部の向きを気にせずに並びの順の積が得られる。
// - キーは座標圧縮する。
//   これから現れるキーを全部 keys に渡してもらい、葉の番号は (キー, そのキーで何番目に作られたか) の順に振る。
//   キーの等しい要素どうしは、要素を作った順 (はじめの列は添字の順、point_set は呼んだ順) に並ぶ。
// 手間はならしで、1 回の問いが O(log u + log n)、全体が O((n + q) log u) と O(q log n)。
// 節は 1 つ 28 byte ほどで、その数は (n + q) log u まで増える。
// procon-judge の yosupo-point-set-range-sort-range-composite の写し (reference.hpp) を、モノイドとキーを受ける形にしたもの。
// ABC237 G のような区間ソートの問題には、キーを値、モノイドを「X の個数」にして使える。
namespace range_sort_sequence_internal {
// 1 MB 以上の確保は 2 MB 境界に寄せ、Linux では huge page を頼む。
template <class T> using Vec= std::vector<T, alloc_internal::Alloc<T>>;
// 可換なモノイドでは使わない欄 ([[no_unique_address]] で場所を取らない)。
struct NoReverse {};
}  // namespace range_sort_sequence_internal
template <class M, class K= long long> class RangeSortSequence {
 static_assert(Monoid<M>, "M にはモノイド (using T、static T ti()、static T op(T, T)) が要る");
 static constexpr bool commutative= requires { typename M::commute; };
 public:
 using T= typename M::T;
 private:
 using NoReverse= range_sort_sequence_internal::NoReverse;
 using Reverse= std::conditional_t<commutative, NoReverse, T>;
 // キーの木の節。
 // 葉は l = r = 0 で自分の値を持ち、内部の節は子を 1 つか 2 つ持つ。
 struct Node {
  int l, r;  // 子 (0 は無し)
  int sz;    // 部分木の葉の数
  T fw;      // 葉の番号の小さい順の積
  [[no_unique_address]] Reverse bw;  // 大きい順の積 (可換なモノイドでは持たない)
 };
 static Reverse reverse_ti() {
  if constexpr(commutative) return Reverse{};
  else return M::ti();
 }
 static Node make_node() { return Node{0, 0, 0, M::ti(), reverse_ti()}; }
 int n_= 0;                // 列の長さ
 int u_= 0;                // 葉の数 (葉の番号は [0, u_))
 int lg_= 0;               // u_ を通る木の深さ (確保する節の数を見積もるのに使う)
 std::vector<K> keyv_;     // 相異なるキー (昇順)
 std::vector<int> keybase_;  // keyv_[i] の葉の先頭
 std::vector<int> keynum_;   // keyv_[i] の葉の数 (keys に入っていた数)
 std::vector<int> keyused_;  // keyv_[i] でこれまでに作った要素の数
 std::vector<int> root_;   // 位置 → 塊のキーの木の根 (塊の左端の位置だけ)
 std::vector<char> rev_;   // 位置 → 塊の向き (キーの降順なら 1。塊の左端の位置だけ)
 std::set<int> starts_;    // 塊の左端の位置
 range_sort_sequence_internal::Vec<Node> pool_;  // 節の置き場 (0 番は空の番兵)
 std::vector<T> pos_;     // 位置のセグメント木 (塊の左端に塊の積)
 int segn_= 1;
 // キー key の次の葉の番号を取り、そのキーの使った数を進める。
 // keys に無いキーか、keys の数を使い切っているときは assert で止まる (build に渡した keys が足りない)。
 int take_leaf(const K& key) {
  auto it= std::lower_bound(keyv_.begin(), keyv_.end(), key);
  assert(it != keyv_.end() && !(key < *it));
  const int i= int(it - keyv_.begin());
  assert(keyused_[i] < keynum_[i]);
  return keybase_[i] + keyused_[i]++;
 }
 [[gnu::always_inline]] int alloc() { pool_.push_back(make_node()); return int(pool_.size()) - 1; }
 // 節 v の値を作り直す。
 // 葉 (子が無い) は値をそのまま持つので何もしない。
 [[gnu::always_inline]] void pull(int v) {
  Node& x= pool_[v];
  const int l= x.l, r= x.r;
  if(!l && !r) return;
  x.sz= (l ? pool_[l].sz : 0) + (r ? pool_[r].sz : 0);
  if(l && r) {
   x.fw= M::op(pool_[l].fw, pool_[r].fw);
   if constexpr(!commutative) x.bw= M::op(pool_[r].bw, pool_[l].bw);
  } else {
   const Node& c= pool_[l ? l : r];
   x.fw= c.fw;
   if constexpr(!commutative) x.bw= c.bw;
  }
 }
 // 空の木に (葉の番号 leaf, 値 x) を 1 つ入れた木を作る。
 // 根は [0, u_) を張る。
 int ins(int lo, int hi, int leaf, T x) {
  const int v= alloc();
  if(hi - lo == 1) {
   pool_[v].sz= 1, pool_[v].fw= x;
   if constexpr(!commutative) pool_[v].bw= x;
   return v;
  }
  const int mid= (lo + hi) >> 1;
  const int c= leaf < mid ? ins(lo, mid, leaf, x) : ins(mid, hi, leaf, x);
  if(leaf < mid) pool_[v].l= c;
  else pool_[v].r= c;
  pull(v);
  return v;
 }
 // 木 v を、葉の番号の小さい方から cnt 個と残りに割る。
 // 左は v をそのまま使い、右は同じ範囲の新しい節 b に移す。
 // どちらの根も [0, u_) を張ったままになる。
 std::pair<int, int> split_tree(int v, int cnt) {
  if(cnt <= 0) return {0, v};
  if(cnt >= pool_[v].sz) return {v, 0};
  const int L= pool_[v].l, R= pool_[v].r;
  const int szl= L ? pool_[L].sz : 0;
  const int b= alloc();
  if(cnt <= szl) {
   const auto [nl, nr]= split_tree(L, cnt);
   pool_[b].l= nr, pool_[b].r= R;
   pool_[v].l= nl, pool_[v].r= 0;
  } else {
   const auto [nl, nr]= split_tree(R, cnt - szl);
   pool_[v].l= L, pool_[v].r= nl;
   pool_[b].l= 0, pool_[b].r= nr;
  }
  pull(v), pull(b);
  return {v, b};
 }
 // 葉の番号の重ならない 2 つの木を併合する。
 // 両方に節がある所は b の側を捨てる。
 // 捨てる節は以後たどらないので、併合の総費用は作った節の総数で抑えられる。
 int merge_trees(int a, int b) {
  if(!a) return b;
  if(!b) return a;
  if(!pool_[a].l && !pool_[a].r) return a;  // 葉どうしは同じ葉の番号にならない
  const int x= merge_trees(pool_[a].l, pool_[b].l);
  const int y= merge_trees(pool_[a].r, pool_[b].r);
  pool_[a].l= x, pool_[a].r= y;
  pull(a);
  return a;
 }
 void set_point(int i, T x) {
  int p= i + segn_;
  pos_[p]= x;
  for(p>>= 1; p; p>>= 1) pos_[p]= M::op(pos_[p << 1], pos_[p << 1 | 1]);
 }
 T range_prod(int l, int r) const {
  T la= M::ti(), ra= M::ti();
  for(l+= segn_, r+= segn_; l < r; l>>= 1, r>>= 1) {
   if(l & 1) la= M::op(la, pos_[l++]);
   if(r & 1) ra= M::op(pos_[--r], ra);
  }
  return M::op(la, ra);
 }
 // 塊の向きに合わせて、塊 i の積を位置 i に書く。
 void set_block(int i) {
  const Node& t= pool_[root_[i]];
  if constexpr(commutative) set_point(i, t.fw);
  else set_point(i, rev_[i] ? t.bw : t.fw);
 }
 // x が塊の左端になるように、x を含む塊を割る。
 // x がすでに左端か x == n なら何もしない。
 void split_at(int x) {
  if(x >= n_) return;
  auto it= starts_.lower_bound(x);
  if(it != starts_.end() && *it == x) return;
  const int b= it == starts_.end() ? n_ : *it;
  const int a= *std::prev(it);
  starts_.insert(x);
  if(!rev_[a]) {
   const auto [t1, t2]= split_tree(root_[a], x - a);
   root_[a]= t1, root_[x]= t2;
  } else {
   // 降順の塊は、前の x - a 個が葉の番号の大きい側になる。
   const auto [t1, t2]= split_tree(root_[a], b - x);
   root_[a]= t2, root_[x]= t1;
  }
  rev_[x]= rev_[a];
  set_block(a), set_block(x);
 }
 public:
 RangeSortSequence()= default;
 // keys には、はじめの列のキーと、これから point_set で使うキーをすべて (同じキーを使う回数も合わせて) 入れる。
 // キーを座標圧縮して葉の番号を振るので、足りないキーで point_set を呼ぶと assert で止まる。
 // キーの等しい要素どうしは、要素を作った順 (はじめの列は添字の順、point_set は呼んだ順) に並ぶ。
 RangeSortSequence(const std::vector<std::pair<K, T>>& init, const std::vector<K>& keys) { build(init, keys); }
 void build(const std::vector<std::pair<K, T>>& init, const std::vector<K>& keys) {
  n_= int(init.size());
  std::vector<K> ks= keys;
  std::sort(ks.begin(), ks.end());
  keyv_.clear(), keybase_.clear(), keynum_.clear(), keyused_.clear();
  for(std::size_t i= 0; i < ks.size();) {
   std::size_t j= i;
   while(j < ks.size() && !(ks[i] < ks[j])) ++j;
   keyv_.push_back(ks[i]);
   keybase_.push_back(int(i));
   keynum_.push_back(int(j - i));
   keyused_.push_back(0);
   i= j;
  }
  u_= int(ks.size());
  lg_= u_ ? int(std::bit_width(unsigned(u_ - 1))) : 0;
  root_.assign(n_, 0), rev_.assign(n_, 0);
  pool_.clear();
  // 1 点の置き換えは両端の 2 か所で塊を割り、割るたびに木の深さの分だけ節が増えるので、予約は u + n ではなく 2u + n を見る。
  pool_.reserve((std::size_t(2) * std::size_t(u_) + std::size_t(n_)) * (std::size_t(lg_) + 2) + 16);
  pool_.push_back(make_node());  // 0 番は番兵
  starts_.clear();
  for(int i= 0; i < n_; ++i) {
   root_[i]= ins(0, u_, take_leaf(init[i].first), init[i].second);
   starts_.insert(i);
  }
  segn_= 1;
  while(segn_ < n_) segn_<<= 1;
  pos_.assign(2 * segn_, M::ti());
  for(int i= 0; i < n_; ++i) set_block(i);
 }
 int size() const { return n_; }
 bool empty() const { return n_ == 0; }
 // i 番目を (キー key, 値 x) の要素に置き換える。
 // key は build に渡した keys に残っていること。
 void point_set(int i, const K& key, T x) {
  assert(0 <= i && i < n_);
  split_at(i), split_at(i + 1);
  rev_[i]= 0;
  root_[i]= ins(0, u_, take_leaf(key), x);
  set_block(i);
 }
 // [l, r) をキーの昇順 (descending なら降順) に並べ替える。
 void sort(int l, int r, bool descending= false) {
  assert(0 <= l && l <= r && r <= n_);
  if(l >= r) return;
  split_at(l), split_at(r);
  auto it= starts_.upper_bound(l);
  while(it != starts_.end() && *it < r) {
   const int i= *it;
   it= starts_.erase(it);
   root_[l]= merge_trees(root_[l], root_[i]);
   set_point(i, M::ti());
  }
  rev_[l]= descending;
  set_block(l);
 }
 // op(a[l], ..., a[r - 1])。
 // 要素の並びの順に掛ける。空なら ti()。
 T prod(int l, int r) {
  assert(0 <= l && l <= r && r <= n_);
  split_at(l), split_at(r);
  return range_prod(l, r);
 }
};
