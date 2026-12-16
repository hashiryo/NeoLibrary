#pragma once
// 速いオンラインの動的連結性。全域森を Link-Cut Tree (SubtreeLinkCutTree) で持ち、木の辺を切ったときに
// 代わりの辺があるかを、非木辺ごとに振った 64 bit の乱数の xor で判定する。辺の追加と削除、連結性、
// 連結成分の頂点数と積をオンラインで答える。
//   RandomizedOnlineDynamicConnectivity<M> f(n);
//   int id = f.link(u, v);        // 辺 (u, v) を足し、辺の番号 (link した順に 0 から) を返す。平行辺と自己ループもよい
//   f.cut(id);                    // 辺の番号 id の辺を消す。生きている辺を指すこと
//   f.cut(u, v);                  // 生きている辺 (u, v) のうち、最後に link したものを消す
//   bool c = f.connected(u, v);   // 連結か
//   int s = f.size(v);            // v の連結成分の頂点数
//   int k = f.component_count();  // 連結成分の数
//   bool e = f.is_tree_edge(id);  // 辺の番号 id の辺がいま全域森の辺か
//   M を持つとき: f.set(v, x)、T y = f.get(v)、T z = f.prod(v) (v の成分の積)
// 正しさは乱数に依存する。木の辺を切ったとき、片側の頂点の値 (その頂点に接する生きている非木辺の
// 乱数の xor) を側の頂点すべてで xor すると、両端が同じ側にある非木辺は 2 回現れて打ち消え、
// 切った所を渡る非木辺の乱数の xor だけが残る。0 なら渡る辺が無いとみなして成分を分け、0 でなければ
// 小さい側を幅優先でたどり、渡る辺が見つかった時点で止めて森に足す。xor が偶然 0 になる
// (1 回の判定で 2^-64 ほど) と、渡る辺があるのに成分を分けてしまう。最悪計算量の保証は無い
// (代わりの辺があるのに小さい側が大きい入力で、走査が側の大きさに比例して遅くなる)。
// 乱数の種は作るたびに時計と this から作り直す。
// M は可換群 (using T、static T ti()、static T op(T, T)、using commute、static T inv(T))。M= void のときは
// 連結性と辺の切り貼りだけ。可換群なのは、SubtreeLinkCutTree が仮想の子の集約を access のたびに
// 足し引きするため。
// 森は NeoLibrary の SubtreeLinkCutTree (可換群の部分木の積) に、成分の頂点数と乱数の xor と M の積を
// まとめた可換群を渡して持たせる。中に Link-Cut Tree を書いた同じ算法の版と比べたが、LOJ 122 の
// 5 ケースではこちらの時間が 0.24 倍から 0.70 倍だった (記録は md にある)。
// OnlineDynamicConnectivity との違い: こちらは速いが、最悪計算量の保証が無く、M は可換群に限る。
// 平行辺と自己ループを受け、同じ型のインスタンスを同時に何個でも作れる (OnlineDynamicConnectivity は
// 型ごとに節の置き場を共有するので同時に 2 つ作れない)。
#include <cassert>
#include <chrono>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/ds/hash/HashMap.hpp"
#include "neo/base/ds/tree/LinkCutTree.hpp"

namespace randomized_online_dynamic_connectivity_internal {
// 全域森の LinkCutTree に渡す可換群。成分の頂点数 (cnt) と、頂点に接する生きている非木辺の乱数の
// xor (x) と、M の積 (prod) を 1 つの値にまとめる。M= void のときは prod を持たない。
template <class M, bool = std::is_void_v<M>>
struct GroupShape {
 struct T {
  int cnt;
  std::uint64_t x;
  typename M::T prod;
 };
 using MT= typename M::T;
};
template <class M>
struct GroupShape<M, true> {
 using T= std::pair<int, std::uint64_t>;
 struct MT {};
};
template <class M>
struct Aggregate {
 using Shape= GroupShape<M>;
 using T= typename Shape::T;
 using MT= typename Shape::MT;
 using commute= void;
 static T ti() {
  if constexpr (std::is_void_v<M>) return {0, 0};
  else return {0, 0, M::ti()};
 }
 static T op(T a, T b) {
  if constexpr (std::is_void_v<M>) return {a.first + b.first, a.second ^ b.second};
  else return {a.cnt + b.cnt, a.x ^ b.x, M::op(a.prod, b.prod)};
 }
 static T inv(T a) {
  if constexpr (std::is_void_v<M>) return {-a.first, a.second};
  else return {-a.cnt, a.x, M::inv(a.prod)};
 }
};
}  // namespace randomized_online_dynamic_connectivity_internal

template <class M= void>
class RandomizedOnlineDynamicConnectivity {
 using Agg= randomized_online_dynamic_connectivity_internal::Aggregate<M>;
 using T= typename Agg::T;
 using MT= typename Agg::MT;
 static constexpr bool product= !std::is_void_v<M>;
 static_assert(std::is_void_v<M> || (Commutative<M> && Group<M>), "RandomizedOnlineDynamicConnectivity の M は可換群 (using T、ti、op、commute、inv) を渡す");
 struct Edge {
  int a, b;
  std::uint64_t r;
  int pos_nt0, pos_nt1, pos_tree0, pos_tree1;
  bool tree;
 };
 int n_, comps_;
 SubtreeLinkCutTree<Agg> lct_;
 std::vector<Edge> edges_;
 std::vector<int> prev_, next_;
 std::vector<char> removed_;
 HashMap<int> head_;
 std::vector<std::vector<int>> nt_, tr_;
 std::vector<std::uint64_t> xval_;
 std::vector<MT> pval_;
 std::vector<int> vis_, side_;
 std::uint64_t rng_;
 int stamp_= 0;
 static std::uint64_t mix(std::uint64_t z) {
  z= (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z= (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  return z ^ (z >> 31);
 }
 std::uint64_t next_random() {
  std::uint64_t z= mix(rng_+= 0x9E3779B97F4A7C15ull);
  return z ? z : 1;
 }
 static std::uint64_t pair_key(int u, int v) {
  if (u > v) std::swap(u, v);
  return (std::uint64_t)(std::uint32_t)u << 32 | (std::uint32_t)v;
 }
 static int count_of(const T& v) {
  if constexpr (product) return v.cnt;
  else return v.first;
 }
 static std::uint64_t xor_of(const T& v) {
  if constexpr (product) return v.x;
  else return v.second;
 }
 static MT prod_of(const T& v) {
  if constexpr (product) return v.prod;
  else return MT{};
 }
 T value_of(int v) const {
  if constexpr (product) return T{1, xval_[v], pval_[v]};
  else return T{1, xval_[v]};
 }
 void push_nt(int id, int k) {
  Edge& e= edges_[id];
  std::vector<int>& l= nt_[k ? e.b : e.a];
  l.push_back(id);
  (k ? e.pos_nt1 : e.pos_nt0)= int(l.size()) - 1;
 }
 void pop_nt(int id, int k) {
  Edge& e= edges_[id];
  const int v= k ? e.b : e.a;
  std::vector<int>& l= nt_[v];
  const int pos= k ? e.pos_nt1 : e.pos_nt0, last= l.back();
  l[pos]= last, l.pop_back();
  if (pos < int(l.size())) {
   Edge& f= edges_[last];
   (f.a == v ? f.pos_nt0 : f.pos_nt1)= pos;
  }
 }
 void push_tr(int id, int k) {
  Edge& e= edges_[id];
  std::vector<int>& l= tr_[k ? e.b : e.a];
  l.push_back(id);
  (k ? e.pos_tree1 : e.pos_tree0)= int(l.size()) - 1;
 }
 void pop_tr(int id, int k) {
  Edge& e= edges_[id];
  const int v= k ? e.b : e.a;
  std::vector<int>& l= tr_[v];
  const int pos= k ? e.pos_tree1 : e.pos_tree0, last= l.back();
  l[pos]= last, l.pop_back();
  if (pos < int(l.size())) {
   Edge& f= edges_[last];
   (f.a == v ? f.pos_tree0 : f.pos_tree1)= pos;
  }
 }

 public:
 explicit RandomizedOnlineDynamicConnectivity(int n= 0): n_(n), comps_(n), lct_(n), nt_(n), tr_(n), xval_(n, 0), vis_(n, 0) {
  if constexpr (product) pval_.assign(n, M::ti());
  for (int i= 0; i < n; ++i) lct_.set(i, value_of(i));
  const std::uint64_t t= (std::uint64_t)std::chrono::steady_clock::now().time_since_epoch().count();
  rng_= mix(t ^ (std::uint64_t)(std::uintptr_t)this);
 }
 int size() const { return n_; }
 int component_count() const { return comps_; }
 // 辺の番号 id の辺がいま全域森の辺か。生きている辺を指すこと。
 bool is_tree_edge(int id) const {
  assert(0 <= id && id < int(edges_.size()));
  return edges_[id].tree;
 }
 // 辺 (u, v) を足し、辺の番号 (link した順に 0 から) を返す。平行辺と自己ループもよい。
 int link(int u, int v) {
  assert(0 <= u && u < n_ && 0 <= v && v < n_);
  const int id= int(edges_.size());
  const std::uint64_t r= next_random();
  edges_.push_back(Edge{u, v, r, -1, -1, -1, -1, false});
  const std::uint64_t k= pair_key(u, v);
  const int h= head_.get(k, -1);
  prev_.push_back(h), next_.push_back(-1), removed_.push_back(0);
  if (h >= 0) next_[h]= id;
  head_.set(k, id);
  if (u == v) return id;
  if (lct_.connected(u, v)) {
   push_nt(id, 0), push_nt(id, 1);
   xval_[u]^= r, xval_[v]^= r;
   lct_.set(u, value_of(u)), lct_.set(v, value_of(v));
  } else {
   edges_[id].tree= true;
   push_tr(id, 0), push_tr(id, 1);
   lct_.link(u, v);
   --comps_;
  }
  return id;
 }
 // 辺の番号 id の辺を消す。生きている辺を指すこと。
 void cut(int id) {
  assert(0 <= id && id < int(edges_.size()));
  assert(!removed_[id]);
  removed_[id]= 1;
  const Edge& e= edges_[id];
  const int u= e.a, v= e.b;
  const std::uint64_t k= pair_key(u, v);
  const int o= prev_[id], nx= next_[id];
  if (nx >= 0) prev_[nx]= o;
  else head_.set(k, o);
  if (o >= 0) next_[o]= nx;
  prev_[id]= next_[id]= -1;
  if (u == v) return;
  if (!e.tree) {
   const std::uint64_t r= e.r;
   pop_nt(id, 0), pop_nt(id, 1);
   xval_[u]^= r, xval_[v]^= r;
   lct_.set(u, value_of(u)), lct_.set(v, value_of(v));
   return;
  }
  pop_tr(id, 0), pop_tr(id, 1);
  lct_.cut(u, v);
  ++comps_;
  const T cu= lct_.prod_tree(u);
  if (xor_of(cu) == 0) return;
  const T cv= lct_.prod_tree(v);
  // 小さい側を幅優先でたどり、渡る非木辺が見つかった時点で止める。大きい側の頂点かは、探索の前に
  // 1 回求めた大きい側の木の根と比べる。探索の間は link も cut もしないので、根は変わらない。
  const int small= count_of(cu) <= count_of(cv) ? u : v, big= small == u ? v : u;
  const int big_root= lct_.root(big);
  int found= -1;
  side_.clear(), ++stamp_;
  side_.push_back(small), vis_[small]= stamp_;
  for (std::size_t h= 0; h < side_.size() && found < 0; ++h) {
   const int x= side_[h];
   for (const int eid : nt_[x]) {
    const Edge& f= edges_[eid];
    const int y= f.a == x ? f.b : f.a;
    if (vis_[y] == stamp_) continue;
    if (lct_.root(y) == big_root) {
     found= eid;
     break;
    }
   }
   if (found >= 0) break;
   for (const int eid : tr_[x]) {
    const Edge& f= edges_[eid];
    const int y= f.a == x ? f.b : f.a;
    if (vis_[y] != stamp_) vis_[y]= stamp_, side_.push_back(y);
   }
  }
  assert(found >= 0);
  if (found < 0) return;
  const int a= edges_[found].a, b= edges_[found].b;
  const std::uint64_t r= edges_[found].r;
  edges_[found].tree= true;
  pop_nt(found, 0), pop_nt(found, 1);
  push_tr(found, 0), push_tr(found, 1);
  xval_[a]^= r, xval_[b]^= r;
  lct_.set(a, value_of(a)), lct_.set(b, value_of(b));
  lct_.link(a, b);
  --comps_;
 }
 // 生きている辺 (u, v) のうち、最後に link したものを消す。
 void cut(int u, int v) {
  assert(0 <= u && u < n_ && 0 <= v && v < n_);
  const int id= head_.get(pair_key(u, v), -1);
  assert(id >= 0);
  cut(id);
 }
 bool connected(int u, int v) {
  assert(0 <= u && u < n_ && 0 <= v && v < n_);
  return lct_.connected(u, v);
 }
 // u の連結成分の頂点数。
 int size(int u) {
  assert(0 <= u && u < n_);
  return count_of(lct_.prod_tree(u));
 }
 // 頂点 u の値を x にする。
 void set(int u, const MT& x) {
  static_assert(product, "\"set\" is not available");
  assert(0 <= u && u < n_);
  pval_[u]= x;
  lct_.set(u, value_of(u));
 }
 // 頂点 u の値。
 MT get(int u) {
  static_assert(product, "\"get\" is not available");
  assert(0 <= u && u < n_);
  return pval_[u];
 }
 // u の連結成分の値の積。
 MT prod(int u) {
  static_assert(product, "\"prod\" is not available");
  assert(0 <= u && u < n_);
  return prod_of(lct_.prod_tree(u));
 }
};
