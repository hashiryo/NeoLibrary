#pragma once
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/ds/tree/Tree.hpp"
#include "neo/base/engine/query/Mo.hpp"
#include "neo/base/engine/query/MoWithUpdates.hpp"
// 木のパスの Mo's algorithm。木を括弧列 (Euler tour で各頂点を 2 回並べた長さ 2N の列) に落とし、
// パス u-v をその区間に対応させる。区間の端点を 1 つ動かすと、その位置の頂点が「入る」と「出る」を交互に
// 繰り返すので、add と erase ではなく toggle(v, entering) を渡す。entering が真なら v が区間に入り、偽なら出る。
//   MoOnTree mo(n);
//   mo.add_edge(u, v);
//   mo.query(u, v);
//   mo.build(root);             // 辺とクエリを足したあとに 1 回
//   mo.run(toggle, out);
// 骨格 Tree を先に作ってあるときは、そちらを渡せる (木を 2 回作らない)。木は build まで生きていること。
//   MoOnTree mo(tree);
//   mo.query(u, v);
//   mo.build(root);             // 骨格の根を渡す
//   mo.run(toggle, out);
// パスに LCA が入らない形の区間では、答えるときだけ LCA を足して外す。LCA は骨格 Tree の lca を使う。
// 辺の列から作ったときも、中で骨格を組んで同じ道を通す。括弧列は、骨格の位置 i の頂点の入る位置を
// 2i - 深さ、出る位置を 2(i + 部分木の大きさ) - 深さ - 1 として作る。
// 計算量は O((N + Q) sqrt(N) T) 程度で、T は toggle 1 回の計算量。木が連結であることを前提にする (森は assert で止める)。
struct MoOnTree {
 int n_= 0;
 std::vector<std::pair<int, int>> edges_;
 std::vector<int> qu_, qv_;
 std::vector<int> tour_, in_, out_;
 // 骨格から作ったときの骨格。build まで生きていること (build のあとは使わない)。
 const Tree* tree_= nullptr;
 std::vector<int> ql_, qr_, extra_;
 std::vector<char> on_;
 MoOnTree()= default;
 explicit MoOnTree(int n): n_(n) {}
 explicit MoOnTree(const Tree& tree): n_((int)tree.size()), tree_(&tree) {}
 MoOnTree(const Tree&&)= delete;  // build まで骨格を持つので、一時オブジェクトは受けない
 int size() const { return n_; }
 void add_edge(int u, int v) {
  edges_.emplace_back(u, v);
  if(n_ <= u) n_= u + 1;
  if(n_ <= v) n_= v + 1;
 }
 void query(int u, int v) {
  qu_.push_back(u), qv_.push_back(v);
  if(n_ <= u) n_= u + 1;
  if(n_ <= v) n_= v + 1;
 }
 // 骨格 t から、括弧列とクエリの区間 [ql, qr) と足す LCA (extra、不要なら -1) を作る。
 // t の根を root にした 1 本の木だけを受ける。
 void build_from(const Tree& t, int root) {
  assert(t.subtree_size(root) == n_);  // 森は受けない
  in_.resize(n_), out_.resize(n_), tour_.resize(2 * std::size_t(n_));
  for(int v= 0; v < n_; ++v) {
   const int i= t.to_seq(v), d= t.depth(v);
   in_[v]= 2 * i - d, out_[v]= 2 * (i + t.subtree_size(v)) - d - 1;
   tour_[in_[v]]= v, tour_[out_[v]]= v;
  }
  const int q= (int)qu_.size();
  ql_.resize(q), qr_.resize(q), extra_.resize(q);
  for(int i= 0; i < q; ++i) {
   int u= qu_[i], v= qv_[i];
   if(in_[u] > in_[v]) std::swap(u, v);
   const int w= t.lca(u, v);
   if(w == u) ql_[i]= in_[u], qr_[i]= in_[v] + 1, extra_[i]= -1;
   else ql_[i]= out_[u], qr_[i]= in_[v] + 1, extra_[i]= w;
  }
 }
 // 辺の列から骨格を組んで、同じ道を通す。
 void build_edges(int root) {
  Tree t(n_, edges_, root);
  build_from(t, root);
 }
 // 骨格を組み (骨格を渡したときはそれをそのまま使い)、クエリを区間 [ql, qr) と、足す LCA (extra、不要なら -1) に直す。
 void build(int root= 0) {
  if(n_ == 0) return;
  if(tree_ != nullptr) {
   assert(edges_.empty());
   assert(tree_->size() == std::size_t(n_));
   build_from(*tree_, root);
  } else build_edges(root);
 }
 bool is_on(int v) const { return on_[v]; }
 template <class Toggle, class Out>
 void run(const Toggle& toggle, const Out& out) {
  Mo mo;
  for(int i= 0; i < (int)ql_.size(); ++i) mo.query(ql_[i], qr_[i]);
  on_.assign(n_, 0);
  auto tg= [&](int p) {
   const int v= tour_[p];
   toggle(v, on_[v] == 0);
   on_[v]^= 1;
  };
  auto ov= [&](int id) {
   const int w= extra_[id];
   if(w >= 0 && !on_[w]) {
    toggle(w, true), on_[w]= 1, out(id), toggle(w, false), on_[w]= 0;
   } else out(id);
  };
  mo.run(tg, tg, ov);
 }
 template <class Toggle, class Out>
 void run_hilbert(const Toggle& toggle, const Out& out) {
  Mo mo;
  for(int i= 0; i < (int)ql_.size(); ++i) mo.query(ql_[i], qr_[i]);
  on_.assign(n_, 0);
  auto tg= [&](int p) {
   const int v= tour_[p];
   toggle(v, on_[v] == 0);
   on_[v]^= 1;
  };
  auto ov= [&](int id) {
   const int w= extra_[id];
   if(w >= 0 && !on_[w]) {
    toggle(w, true), on_[w]= 1, out(id), toggle(w, false), on_[w]= 0;
   } else out(id);
  };
  mo.run_hilbert(tg, tg, ov);
 }
};

// 木のパスに時間軸を足した Mo's algorithm。クエリ (u, v, t) を集める。t は適用済みの更新の数。
// apply(t, on) と undo(t, on) の on は、そのときどの頂点が区間に入っているか (on[v] が真なら入っている)。
// 更新の頂点が on なら答えも直す。
struct MoOnTreeWithUpdates {
 MoOnTree tree_;
 std::vector<int> qt_;
 MoOnTreeWithUpdates()= default;
 explicit MoOnTreeWithUpdates(int n): tree_(n) {}
 explicit MoOnTreeWithUpdates(const Tree& tree): tree_(tree) {}
 MoOnTreeWithUpdates(const Tree&&)= delete;  // 中の MoOnTree と同じ理由
 int size() const { return tree_.n_; }
 void add_edge(int u, int v) { tree_.add_edge(u, v); }
 void query(int u, int v, int t) {
  tree_.query(u, v);
  qt_.push_back(t);
 }
 void build(int root= 0) {
  assert(qt_.size() == tree_.qu_.size());
  tree_.build(root);
 }
 bool is_on(int v) const { return tree_.on_[v]; }
 template <class Toggle, class Apply, class Undo, class Out>
 void run(const Toggle& toggle, const Apply& apply, const Undo& undo, const Out& out) {
  MoWithUpdates mo;
  for(int i= 0; i < (int)tree_.ql_.size(); ++i) mo.query(tree_.ql_[i], tree_.qr_[i], qt_[i]);
  tree_.on_.assign(tree_.n_, 0);
  auto tg= [&](int p) {
   const int v= tree_.tour_[p];
   toggle(v, tree_.on_[v] == 0);
   tree_.on_[v]^= 1;
  };
  auto ap= [&](int t, int, int) { apply(t, tree_.on_); };
  auto un= [&](int t, int, int) { undo(t, tree_.on_); };
  auto ov= [&](int id) {
   const int w= tree_.extra_[id];
   if(w >= 0 && !tree_.on_[w]) {
    toggle(w, true), tree_.on_[w]= 1, out(id), toggle(w, false), tree_.on_[w]= 0;
   } else out(id);
  };
  mo.run(tg, tg, tg, tg, ap, un, ov);
 }
};
