#pragma once
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/core/util/radix_sort.hpp"
#include "neo/base/ds/set/FastSet.hpp"
// 区間をキーで並べ替えられる列。
// 要素にキーとモノイドの元を持たせ、[l, r) をキーの昇順か降順に並べ替える問いと、区間の積を答える問いと、1 点を (キー, 値) で置き換える問いを扱う。
// 構造体 M の決まりは SegmentTree と同じで、モノイドは T、ti、op。
// 可換でないモノイドは、塊ごとに葉の番号の昇順と降順の両方の積を持つ (M に using commute = void を書くと省く)。
// キーの型は K (既定は long long) で、比べられる型なら何でもよい。
// - 列を「キーが昇順か降順に並んだ塊」に分け、塊の左端の位置を bitset の集合 (FastSet) で持つ。
// - 塊ごとに、キーを座標圧縮した葉の番号の 2 進トライを持つ。
//   枝分かれのない節は作らないので、内部の節の子はいつも 2 つで、節の数は全体で要素の数の 2 倍より少ない。
//   塊を割るときは、上から降りて葉の番号の小さい方の cnt 個を切り分ける。節は増えない (1 つ減ることがある)。
//   併合は、片方の範囲がもう片方の子に収まるならその子へ降り、範囲が重ならないなら 2 つを子に持つ節を足す。
//   併合の手間は、節を省かないトライの併合以下なので、ならしで抑えられる。
// - 位置のセグメント木には、塊の左端の位置にだけその塊の積 (降順の塊は降順の積) を置く。
//   区間の積は、両端で塊を割ってから位置のセグメント木を引くので、塊の内部の向きを気にせずに並びの順の積が得られる。
//   書き換えた葉は覚えておくだけにして、区間の積を引く直前に祖先をまとめて作り直す。ソートが続いても、同じ節を何度も作り直さない。
// - キーは座標圧縮する。
//   これから現れるキーを全部 keys に渡してもらい、葉の番号は (キー, そのキーで何番目に作られたか) の順に振る。
//   キーの等しい要素どうしは、要素を作った順 (はじめの列は添字の順、point_set は呼んだ順) に並ぶ。
// 手間はならしで、1 回の問いが O(log u + log n)、全体が O((n + q) log u) と O(q log n) (u は keys の長さ)。
// 節は 1 つ 32 byte (可換なモノイドなら 24 byte) ほどで、はじめに 2n 個を確保し、そのあとは増えない。
namespace range_sort_sequence_internal {
// 1 MB 以上の確保は 2 MB 境界に寄せ、Linux では huge page を頼む。
template <class T> using Vec= std::vector<T, alloc_internal::Alloc<T>>;
// 可換なモノイドでは使わない欄 ([[no_unique_address]] で場所を取らない)。
struct NoReverse {};
}  // namespace range_sort_sequence_internal
template <class M, class K= long long> class RangeSortSequence {
 static_assert(Monoid<M>, "M にはモノイド (using T、static T ti()、static T op(T, T)) が要る");
 static constexpr bool commutative= Commutative<M>;
 public:
 using T= typename M::T;
 private:
 using NoReverse= range_sort_sequence_internal::NoReverse;
 using Reverse= std::conditional_t<commutative, NoReverse, T>;
 // キーのトライの節。
 // 葉の番号 v の葉は code = 2v + 1。内部の節は、下の h 桁で分かれるとき、上の桁をそのままにして下を 1 0...0 (h + 1 桁) にした値。
 // code の最下位の 1 の位置が節の高さで、節の下の葉の code は code より小さい側が左の子、大きい側が右の子に入る。
 struct Node {
  unsigned code;
  int sz;    // 部分木の葉の数
  int c[2];  // 子 (葉は使わない)
  T fw;      // 葉の番号の小さい順の積
  [[no_unique_address]] Reverse bw;  // 大きい順の積 (可換なモノイドでは持たない)
 };
 int n_= 0;             // 列の長さ
 std::vector<K> keys_;  // keys を昇順に並べたもの (同じキーは使う回数だけ並ぶ)
 std::vector<int> used_;  // used_[i]: キー keys_[i] (i は最初の位置) でこれまでに作った要素の数
 std::vector<int> root_;  // 位置 → 塊のトライの根 (塊の左端の位置だけ)
 std::vector<char> rev_;  // 位置 → 塊の向き (キーの降順なら 1。塊の左端の位置だけ)
 FastSet starts_;         // 塊の左端の位置
 range_sort_sequence_internal::Vec<Node> pool_;  // 節の置き場 (1..n が葉、n + 1 から先が内部の節)
 std::vector<int> free_;  // 空いている内部の節
 std::vector<T> pos_;     // 位置のセグメント木 (塊の左端に塊の積)
 std::vector<char> mark_;  // 作り直しを待つ節
 std::vector<int> dirty_;  // 作り直しを待つ節の列 (下の段から順に並ぶ)
 int segn_= 1;
 // 葉の番号 leaf の葉に、値 x を書く。
 void set_leaf(int v, int leaf, const T& x) {
  Node& y= pool_[v];
  y.code= 2 * unsigned(leaf) + 1, y.sz= 1, y.fw= x;
  if constexpr(!commutative) y.bw= x;
 }
 // 内部の節 v の値を、子から作り直す。
 [[gnu::always_inline]] void pull(int v) {
  Node& x= pool_[v];
  const Node &l= pool_[x.c[0]], &r= pool_[x.c[1]];
  x.sz= l.sz + r.sz;
  x.fw= M::op(l.fw, r.fw);
  if constexpr(!commutative) x.bw= M::op(r.bw, l.bw);
 }
 // 木 t を、葉の番号の小さい方から k 個と残りに割る (0 < k < t の葉の数)。
 std::pair<int, int> split_tree(int t, int k) {
  const int l= pool_[t].c[0], r= pool_[t].c[1], sl= pool_[l].sz;
  __builtin_prefetch(&pool_[r]);
  if(k < sl) {
   const auto [x, y]= split_tree(l, k);
   pool_[t].c[0]= y, pull(t);
   return {x, t};
  }
  if(k > sl) {
   const auto [x, y]= split_tree(r, k - sl);
   pool_[t].c[1]= x, pull(t);
   return {t, y};
  }
  free_.push_back(t);
  return {l, r};
 }
 // 葉の番号の重ならない 2 つの木を併合する。
 int merge_trees(int a, int b) {
  unsigned ka= pool_[a].code, kb= pool_[b].code;
  if((ka & -ka) < (kb & -kb)) std::swap(a, b), std::swap(ka, kb);
  const unsigned la= ka & -ka;
  if((ka ^ kb) < 2 * la) {  // b の葉はすべて a の範囲に入る
   if(ka == kb) {           // 同じ範囲の内部の節どうし (葉の番号は重ならないので、葉どうしではない)
    // b は子を併合する前に返す。先に返さないと、子の併合で足す節の分だけ置き場が足りなくなる。
    const int a0= pool_[a].c[0], a1= pool_[a].c[1], b0= pool_[b].c[0], b1= pool_[b].c[1];
    free_.push_back(b);
    __builtin_prefetch(&pool_[a1]), __builtin_prefetch(&pool_[b1]);
    const int x= merge_trees(a0, b0), y= merge_trees(a1, b1);
    pool_[a].c[0]= x, pool_[a].c[1]= y;
   } else {
    const int s= kb > ka, x= merge_trees(pool_[a].c[s], b);
    pool_[a].c[s]= x;
   }
   pull(a);
   return a;
  }
  // 範囲が重ならないので、2 つを子に持つ節を足す。高さは code が初めて違う桁。
  const int h= std::bit_width(ka ^ kb) - 1, v= free_.back();
  free_.pop_back();
  pool_[v].code= ((ka >> h) | 1) << h;
  pool_[v].c[ka > kb]= a, pool_[v].c[kb > ka]= b;
  pull(v);
  return v;
 }
 // 位置 i の値を書き換える。祖先は、次に区間の積を引くまで作り直さない。
 [[gnu::always_inline]] void set_point(int i, const T& x) {
  const int p= i + segn_;
  pos_[p]= x;
  if(!mark_[p]) mark_[p]= 1, dirty_.push_back(p);
 }
 // 書き換えた葉の祖先を、下の段から順に 1 回ずつ作り直す。
 void flush() {
  for(std::size_t h= 0; h < dirty_.size(); ++h) {
   const int v= dirty_[h];
   mark_[v]= 0;
   if(v < segn_) pos_[v]= M::op(pos_[2 * v], pos_[2 * v + 1]);
   if(v > 1 && !mark_[v >> 1]) mark_[v >> 1]= 1, dirty_.push_back(v >> 1);
  }
  dirty_.clear();
 }
 T range_prod(int l, int r) {
  flush();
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
  if(x >= n_ || starts_.contains(x)) return;
  const int a= starts_.prev(x);
  int k= x - a;
  if(rev_[a]) {
   // 降順の塊は、前の x - a 個が葉の番号の大きい側になる。
   const int b= starts_.next(x);
   k= (b < 0 ? n_ : b) - x;
  }
  starts_.insert(x);
  const auto [t1, t2]= split_tree(root_[a], k);
  root_[a]= rev_[a] ? t2 : t1, root_[x]= rev_[a] ? t1 : t2;
  rev_[x]= rev_[a];
  set_block(a), set_block(x);
 }
 // キー key の次の葉の番号を取り、そのキーの使った数を進める。
 // keys に無いキーか、keys の数を使い切っているときは assert で止まる (build に渡した keys が足りない)。
 int take_leaf(int i, const K& key) {
  assert(i < int(keys_.size()) && !(key < keys_[i]));
  const int j= i + used_[i]++;
  assert(j < int(keys_.size()) && !(key < keys_[j]));
  return j;
 }
 public:
 RangeSortSequence()= default;
 // keys には、はじめの列のキーと、これから point_set で使うキーをすべて (同じキーを使う回数も合わせて) 入れる。
 // キーを座標圧縮して葉の番号を振るので、足りないキーで point_set を呼ぶと assert で止まる。
 // キーの等しい要素どうしは、要素を作った順 (はじめの列は添字の順、point_set は呼んだ順) に並ぶ。
 RangeSortSequence(const std::vector<std::pair<K, T>>& init, const std::vector<K>& keys) { build(init, keys); }
 void build(const std::vector<std::pair<K, T>>& init, const std::vector<K>& keys) {
  n_= int(init.size());
  std::vector<int> order(n_);
  std::iota(order.begin(), order.end(), 0);
  keys_= keys;
  if constexpr(std::is_integral_v<K> && sizeof(K) <= 8) {
   radix_sort(keys_, [](const K& k) { return k; });
   radix_sort(order, [&](int i) { return init[i].first; });
  } else {
   std::sort(keys_.begin(), keys_.end());
   std::stable_sort(order.begin(), order.end(), [&](int i, int j) { return init[i].first < init[j].first; });
  }
  used_.assign(keys_.size(), 0);
  root_.resize(n_), rev_.assign(n_, 0);
  pool_.assign(std::size_t(2) * std::size_t(n_) + 1, Node{});
  free_.clear(), free_.reserve(n_);
  for(int v= 2 * n_; v > n_; --v) free_.push_back(v);
  // はじめの列の葉の番号は、要素をキーの順にたどりながら keys_ の中の位置を進めて決める (二分探索しない)。
  int p= 0;
  for(const int i: order) {
   const K& key= init[i].first;
   while(p < int(keys_.size()) && keys_[p] < key) ++p;
   root_[i]= i + 1;
   set_leaf(i + 1, take_leaf(p, key), init[i].second);
  }
  starts_= FastSet(n_, [](int) { return true; });
  segn_= 1;
  while(segn_ < n_) segn_<<= 1;
  pos_.assign(2 * std::size_t(segn_), M::ti());
  mark_.assign(2 * std::size_t(segn_), 0), dirty_.clear();
  for(int i= 0; i < n_; ++i) pos_[segn_ + i]= init[i].second;
  for(int i= segn_ - 1; i > 0; --i) pos_[i]= M::op(pos_[2 * i], pos_[2 * i + 1]);
 }
 int size() const { return n_; }
 bool empty() const { return n_ == 0; }
 // i 番目を (キー key, 値 x) の要素に置き換える。
 // key は build に渡した keys に残っていること。
 void point_set(int i, const K& key, T x) {
  assert(0 <= i && i < n_);
  split_at(i), split_at(i + 1);
  // 長さ 1 の塊は葉そのものなので、書き換えるだけでよい。
  const int p= int(std::lower_bound(keys_.begin(), keys_.end(), key) - keys_.begin());
  rev_[i]= 0;
  set_leaf(root_[i], take_leaf(p, key), x);
  set_point(i, x);
 }
 // [l, r) をキーの昇順 (descending なら降順) に並べ替える。
 void sort(int l, int r, bool descending= false) {
  assert(0 <= l && l <= r && r <= n_);
  if(l >= r) return;
  split_at(l), split_at(r);
  for(int i= starts_.next(l + 1); i >= 0 && i < r; i= starts_.next(i + 1)) {
   root_[l]= merge_trees(root_[l], root_[i]);
   starts_.erase(i);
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
