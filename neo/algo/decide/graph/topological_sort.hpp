#pragma once
// 有向グラフのトポロジカルソート (Kahn の方法)。頂点は 0 から n - 1 の番号で、edges は有向辺 (u, v) の列 (u → v)。
//   topological_sort(n, edges): どの辺 (u, v) でも u が v より前に来る頂点の並び。閉路があれば nullopt。O(N + M)
//   topological_sort_min(n, edges): そのうち辞書順で最小の並び。O((N + M) log N)
// 自己ループは閉路。多重辺は本数だけ入次数を増やす。辺の列は EdgeRange なら何でもよい。
#include <cassert>
#include <functional>
#include <optional>
#include <queue>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"

namespace topological_sort_internal {
// 辺の列から、行き先の CSR (start[v] から start[v + 1] までが v の行き先) と入次数を作る。
template <EdgeRange Es> void build(int n, const Es& edges, std::vector<int>& start, std::vector<int>& to, std::vector<int>& indeg) {
 const std::size_t m= edges.size();
 start.assign(n + 1, 0), to.resize(m), indeg.assign(n, 0);
 for(std::size_t i= 0; i < m; ++i) {
  auto [u0, v0]= edges[i];
  const int u= u0, v= v0;
  assert(0 <= u && u < n && 0 <= v && v < n);
  ++start[u + 1], ++indeg[v];
 }
 for(int v= 0; v < n; ++v) start[v + 1]+= start[v];
 std::vector<int> pos(start.begin(), start.end() - 1);
 for(std::size_t i= 0; i < m; ++i) {
  auto [u0, v0]= edges[i];
  to[pos[u0]++]= v0;
 }
}
}  // namespace topological_sort_internal

// 辺 (u, v) について u が v より先に来る頂点の並び。閉路があれば nullopt。
template <EdgeRange Es> std::optional<std::vector<int>> topological_sort(int n, const Es& edges) {
 std::vector<int> start, to, indeg;
 topological_sort_internal::build(n, edges, start, to, indeg);
 std::vector<int> st;
 st.reserve(n);
 for(int v= 0; v < n; ++v)
  if(!indeg[v]) st.push_back(v);
 std::vector<int> order;
 order.reserve(n);
 while(!st.empty()) {
  const int u= st.back();
  st.pop_back(), order.push_back(u);
  for(int i= start[u]; i < start[u + 1]; ++i)
   if(--indeg[to[i]] == 0) st.push_back(to[i]);
 }
 if(int(order.size()) != n) return std::nullopt;
 return order;
}

// 辞書順で最小の並び。閉路があれば nullopt。入次数 0 の頂点を最小のものから取り出す。
template <EdgeRange Es> std::optional<std::vector<int>> topological_sort_min(int n, const Es& edges) {
 std::vector<int> start, to, indeg;
 topological_sort_internal::build(n, edges, start, to, indeg);
 std::priority_queue<int, std::vector<int>, std::greater<int>> pq;
 for(int v= 0; v < n; ++v)
  if(!indeg[v]) pq.push(v);
 std::vector<int> order;
 order.reserve(n);
 while(!pq.empty()) {
  const int u= pq.top();
  pq.pop(), order.push_back(u);
  for(int i= start[u]; i < start[u + 1]; ++i)
   if(--indeg[to[i]] == 0) pq.push(to[i]);
 }
 if(int(order.size()) != n) return std::nullopt;
 return order;
}
