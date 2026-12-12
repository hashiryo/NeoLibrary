#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <span>
#include <type_traits>
#include <vector>
#include "neo/base/core/util/alloc.hpp"
// 点分木 (重心木)。重みつきの木を受け、各頂点の点分木の祖先と、祖先までの重みつき距離を持つ。木の形は変えない。
// 値や有効・無効の書き換えは、この上に載せる問いの型 (DynamicTreeNearest、DynamicTreeDistanceSum、
// DynamicTreeDistanceRangeSum) が受ける。
//   CentroidTree<W> ct(n, es);  // es は (u, v, w) の並び (0 始まり)。森でもよい
//   ct.size()            頂点の数
//   ct.parent(c)         点分木の親 (根は -1)
//   ct.child_count(c)    点分木の子の数
//   ct.children(c)       点分木の子の並び (std::span<const int>)
//   ct.attach(c)         成分の取付の辺の相手 (親の重心に隣り合う C_c の頂点。根は -1)
//   ct.adjacent(v)       原木での v の隣の頂点の並び (std::span<const int>)
//   ct.adjacent_weights(v) その辺の重みの並び (std::span<const W>、adjacent(v) と同じ順)
//   ct.depth(v)          祖先の数 (v 自身を含む)
//   ct.ancestor(v, i)    i 番目の祖先 (0 が v、depth(v) - 1 が根)
//   ct.dist(v, i)        i 番目の祖先までの重みつき距離
// 祖先の並びは、点分木の親をたどる順と一致する。距離は平らな配列に W (既定は int) で詰め、頂点ごとに
// stride 個の枠を取る。点分木の深さは log2(N) + 1 以下なので、N = 10^5 でも 18 個で足りる。
// 辺の本数は n - 木の数 (森でもよい)。重みは W に収まること。距離は W で足すので、あふれるときは W を広げる。
namespace centroid_tree_internal {
template <class T, std::size_t OFF> using Vec= std::vector<T, alloc_internal::AllocNoInit<T, OFF>>;
}  // namespace centroid_tree_internal
template <class W = int> class CentroidTree {
 static_assert(std::is_arithmetic_v<W>, "CentroidTree の W は数値型 (int など) を渡す");
 using Vec= centroid_tree_internal::Vec<int, 0>;
 int n_= 0, stride_= 0;
 Vec par_;                            // 点分木の親
 Vec ch_st_;                          // 子の並びの区切り (n + 1)
 Vec ch_;                             // 点分木の子の並び
 Vec att_;                            // 成分の取付の辺の相手 (親の重心に隣り合う C_c の頂点。根は -1)
 Vec adj_st_;                         // 原木の隣接の区切り (n + 1)
 Vec adj_to_;                         // 原木の隣の頂点
 centroid_tree_internal::Vec<W, 0> adj_wt_;  // 原木の辺の重み (adj_to_ と同じ順)
 centroid_tree_internal::Vec<int, 64> cnt_;   // 祖先の数
 centroid_tree_internal::Vec<W, 128> dtab_;   // 頂点ごとに stride_ 個。手前から i 番目の祖先までの距離
 void build(int n, const std::vector<std::array<int, 3>>& es) {
  n_= n, par_.assign(std::size_t(n), -1), cnt_.assign(std::size_t(n), 0);
  if (n <= 0) {
   stride_= 0, dtab_.clear(), ch_st_.assign(1, 0), ch_.clear(), att_.clear(), adj_st_.clear(), adj_to_.clear(), adj_wt_.clear();
   return;
  }
  // 点分木の深さは log2(n) + 1 以下。祖先の数を数える配列の枠を、その分だけ取る。
  stride_= 1;
  while ((std::size_t(1) << stride_) < std::size_t(n)) ++stride_;
  ++stride_;
  dtab_.resize(std::size_t(n) * stride_);
  // 重みつき隣接の CSR。頂点は 0 始まり、辺は n - 木の数 本 (森でもよい)。殻の向きの前計算にも使うので残す。
  const int m= int(es.size());
  adj_st_.assign(std::size_t(n) + 1, 0);
  for (const auto& e : es) ++adj_st_[std::size_t(e[0]) + 1], ++adj_st_[std::size_t(e[1]) + 1];
  for (int v= 0; v < n; ++v) adj_st_[std::size_t(v) + 1]+= adj_st_[std::size_t(v)];
  adj_to_.resize(2 * std::size_t(m));
  adj_wt_.resize(2 * std::size_t(m));
  {
   std::vector<int> f(adj_st_.begin(), adj_st_.end() - 1);
   for (const auto& e : es) {
    const int a= e[0], b= e[1];
    const std::size_t pa= std::size_t(f[a]++), pb= std::size_t(f[b]++);
    adj_to_[pa]= b, adj_wt_[pa]= W(e[2]);
    adj_to_[pb]= a, adj_wt_[pb]= W(e[2]);
   }
  }
  const auto& st= adj_st_;
  const auto& to= adj_to_;
  const auto& wt= adj_wt_;
  // 重心分解。成分を集めて重心を選び、重心からの重みつき距離を成分の頂点に配る、を繰り返す。再帰しない。
  std::vector<int> sz(std::size_t(n), 0), p1(std::size_t(n), -1), p2(std::size_t(n), -1);
  att_.assign(std::size_t(n), -1);
  centroid_tree_internal::Vec<W, 192> dist(std::size_t(n), W(0));
  centroid_tree_internal::Vec<char, 64> dead(std::size_t(n), 0);
  std::vector<int> comp, q;
  comp.reserve(std::size_t(n)), q.reserve(std::size_t(n));
  std::vector<std::pair<int, int>> stk;
  stk.reserve(std::size_t(n));
  for (int s= 0; s < n; ++s) {
   if (dead[s]) continue;
   stk.push_back({s, -1});
   while (!stk.empty()) {
    const int r= stk.back().first, pc= stk.back().second;
    stk.pop_back();
    // 成分を集め、根 r からの親を残す。
    comp.clear(), comp.push_back(r), p1[r]= -1;
    for (std::size_t i= 0; i < comp.size(); ++i) {
     const int v= comp[i];
     for (int e= st[v]; e < st[v + 1]; ++e) {
      const int u= to[e];
      if (dead[u] || u == p1[v]) continue;
      p1[u]= v, comp.push_back(u);
     }
    }
    const int total= int(comp.size());
    // 部分木の大きさ。
    for (int i= total; i--;) {
     const int v= comp[i];
     int s2= 1;
     for (int e= st[v]; e < st[v + 1]; ++e) {
      const int u= to[e];
      if (!dead[u] && p1[u] == v) s2+= sz[u];
     }
     sz[v]= s2;
    }
    // 重心。どの隣を切っても残りが半分以下になる頂点。
    int c= r;
    for (const int u : comp) {
     int mx= total - sz[u];
     for (int e= st[u]; e < st[u + 1]; ++e) {
      const int v= to[e];
      if (!dead[v] && p1[v] == u && sz[v] > mx) mx= sz[v];
     }
     if (mx * 2 <= total) {
      c= u;
      break;
     }
    }
    par_[c]= pc;
    // c からの重みつき距離。木なので、幅優先の親をたどる道がそのまま最短の道になる。
    q.clear(), q.push_back(c), p2[c]= -1, dist[c]= 0;
    for (std::size_t i= 0; i < q.size(); ++i) {
     const int v= q[i];
     assert(cnt_[v] < stride_);  // 点分木の深さの上限
     dtab_[std::size_t(v) * stride_ + cnt_[v]++]= dist[v];
     for (int e= st[v]; e < st[v + 1]; ++e) {
      const int u= to[e];
      if (dead[u] || u == p2[v]) continue;
      p2[u]= v, dist[u]= dist[v] + wt[e], q.push_back(u);
     }
    }
    assert(int(q.size()) == total);  // 辺の本数が n - 木の数 でないと、成分を回りきらない
    // 成分の取付の辺 (r, pc) を残す。r は親の重心に隣り合う C_c の頂点で、殻の向きの前計算に使う。
    if (pc >= 0) att_[c]= r;
    dead[c]= 1;
    for (int e= st[c]; e < st[c + 1]; ++e) {
     const int u= to[e];
     if (!dead[u]) stk.push_back({u, c});
    }
   }
  }
  // 記録した距離は点分木の根から手前への順なので、v が先頭に来るよう反転する。
  for (int v= 0; v < n; ++v) {
   W* p= dtab_.data() + std::size_t(v) * stride_;
   std::reverse(p, p + cnt_[v]);
  }
  // 点分木の子の並びを CSR で持つ。子の数を数えて区切りを出し、親から子へ詰める。
  ch_st_.assign(std::size_t(n) + 1, 0);
  for (int v= 0; v < n; ++v)
   if (par_[v] >= 0) ++ch_st_[std::size_t(par_[v]) + 1];
  for (int v= 0; v < n; ++v) ch_st_[std::size_t(v) + 1]+= ch_st_[std::size_t(v)];
  ch_.resize(std::size_t(ch_st_[std::size_t(n)]));
  {
   std::vector<int> f(ch_st_.begin(), ch_st_.end() - 1);
   for (int v= 0; v < n; ++v)
    if (par_[v] >= 0) ch_[f[par_[v]]++]= v;
  }
 }
public:
 CentroidTree()= default;
 CentroidTree(int n, const std::vector<std::array<int, 3>>& es) { build(n, es); }
 [[gnu::always_inline]] int size() const { return n_; }
 [[gnu::always_inline]] int parent(int c) const { return par_[c]; }
 [[gnu::always_inline]] int child_count(int c) const { return ch_st_[std::size_t(c) + 1] - ch_st_[std::size_t(c)]; }
 // 子の並び。この木が生きている間だけ有効。
 [[gnu::always_inline]] std::span<const int> children(int c) const {
  return {ch_.data() + ch_st_[std::size_t(c)], std::size_t(child_count(c))};
 }
 // 成分 C_c の取付の辺の相手 (親の重心に隣り合う C_c の頂点)。根では -1。
 [[gnu::always_inline]] int attach(int c) const { return att_[c]; }
 // 原木での v の隣の頂点の並び。返す範囲はこの木が生きている間だけ有効。
 [[gnu::always_inline]] std::span<const int> adjacent(int v) const {
  return {adj_to_.data() + adj_st_[std::size_t(v)], std::size_t(adj_st_[std::size_t(v) + 1] - adj_st_[std::size_t(v)])};
 }
 // adjacent(v) と同じ並びの辺の重み。
 [[gnu::always_inline]] std::span<const W> adjacent_weights(int v) const {
  return {adj_wt_.data() + adj_st_[std::size_t(v)], std::size_t(adj_st_[std::size_t(v) + 1] - adj_st_[std::size_t(v)])};
 }
 [[gnu::always_inline]] int depth(int v) const { return cnt_[v]; }
 [[gnu::always_inline]] int ancestor(int v, int i) const {
  assert(0 <= i && i < cnt_[v]);
  while (i--) v= par_[v];
  return v;
 }
 [[gnu::always_inline]] W dist(int v, int i) const { return dtab_[std::size_t(v) * stride_ + i]; }
};
