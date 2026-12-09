#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <functional>
#include <limits>
#include <optional>
#include <queue>
#include <ranges>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/graph/adjacency.hpp"
// 重みつきのグラフの、辺の重みの和がいちばん小さい閉路を求める。自己ループ (長さ 1) も閉路とみなし、続けて通る
// 頂点の列と辺の番号を返す。閉路は長さ 2 以上でもよい (同じ 2 頂点を結ぶ平行な辺 2 本を使う閉路も閉路)。閉路が無ければ
// std::nullopt を返す。
//   minimum_cost_cycle_directed(n, es, w): 有向。辺 i は es[i] の [0] から [1] へ向かう。同じ辺を逆向きに使う
//     閉路は無い (有向なので辺は一方向)。
//   minimum_cost_cycle_undirected(n, es, w): 無向。同じ辺を往復する閉路は数えない (辺を 1 本ずつしか使わない)。
// es は要素を構造化束縛で 2 つの端点に分けられる並びなら何でもよく (EdgeRange)、w は辺の番号で引く重みの並び。
// 重みは 0 以上で、閉路の重みの和が w の要素の型に収まること。頂点は 0 から n - 1 の番号。
// 返すのは {重みの和, 閉路の頂点の列, 閉路の辺の番号の列} で、vertex[0] == vertex.back()、edge[i] は vertex[i] から
// vertex[i + 1] への辺。無向でも edge[i] の向きは気にしない (逆向きに通ることもある)。
//
// どちらも、閉路の番号がいちばん小さい頂点を r として 1 回ずつ Dijkstra を回す。r より小さい頂点を通らない縛りで
// r から Dijkstra すると、r へ戻る最短の道が r をいちばん小さい頂点とする最小の閉路になる (有向)。無向は、最短路の
// 木に無い辺 (a, b) を 1 本足し、r から a と r から b への木の道と合わせて閉路を作る。木の道が共有する先頭は
// いちばん深い共通の頂点で切り、閉路にする。O(n * (m log n))。重みが 0 の辺があってもよい。
template <class T> struct MinimumCostCycle {
 T weight;                 // 閉路の辺の重みの和
 std::vector<int> vertex;  // 閉路の頂点の列。vertex[0] == vertex.back() で、長さは辺の数 + 1
 std::vector<int> edge;    // 閉路の辺の番号。edge[i] は vertex[i] から vertex[i + 1] へ進む辺
};
namespace minimum_cost_cycle_internal {
template <class Cost, EdgeRange Es, class Ws> void check_input(int n, const Es& es, const Ws& w) {
 assert(n >= 0);
 assert((std::size_t)es.size() == std::size_t(std::size(w)));
 const int m= (int)es.size();
 for(int e= 0; e < m; ++e) {
  const auto& [a, b]= es[e];
  assert(0 <= a && a < n && 0 <= b && b < n);
  (void)a, (void)b;
  if constexpr(std::is_signed_v<Cost>) assert(w[e] >= 0);
 }
}
}  // namespace minimum_cost_cycle_internal
// 有向グラフの最小費用閉路。O(n * (m log n))。
template <EdgeRange Es, class Ws>
std::optional<MinimumCostCycle<std::ranges::range_value_t<Ws>>> minimum_cost_cycle_directed(int n, const Es& es, const Ws& w) {
 using Cost= std::ranges::range_value_t<Ws>;
 namespace internal= minimum_cost_cycle_internal;
 internal::check_input<Cost>(n, es, w);
 const int m= (int)es.size();
 if(m == 0 || n == 0) return std::nullopt;
 const Cost INF= std::numeric_limits<Cost>::max();
 const auto csr= adjacency_arc(n, es, Dir::forward);
 using Item= std::pair<Cost, int>;
 std::vector<Cost> dist(n);
 std::vector<int> par_e(n), best_vs, best_es;
 Cost best= INF;
 for(int r= 0; r < n; ++r) {
  std::fill(dist.begin() + r, dist.end(), INF), par_e[r]= -1;
  // r から出る辺で始める (dist[r] = 0 にしない。r へ戻る道の長さを dist[r] で受ける)。
  std::priority_queue<Item, std::vector<Item>, std::greater<Item>> pq;
  for(const Arc a: csr[r]) {
   if(a.to < r) continue;
   const Cost c= w[a.id];
   if(c < dist[a.to]) dist[a.to]= c, par_e[a.to]= a.id, pq.push({c, a.to});
  }
  while(!pq.empty()) {
   const auto [d, v]= pq.top();
   pq.pop();
   if(d != dist[v]) continue;
   if(v == r) break;  // 非負の重みなので、r を初めて取り出したときが最短
   for(const Arc a: csr[v]) {
    if(a.to < r) continue;
    const Cost nd= d + w[a.id];
    if(nd < dist[a.to]) dist[a.to]= nd, par_e[a.to]= a.id, pq.push({nd, a.to});
   }
  }
  if(dist[r] >= best) continue;
  best= dist[r];
  best_vs.assign(1, r), best_es.clear();
  while(true) {
   const int e= par_e[best_vs.back()];
   assert(e >= 0);
   best_es.push_back(e);
   const int u= (int)es[e][0];
   best_vs.push_back(u);
   if(u == r) break;
  }
  std::reverse(best_vs.begin(), best_vs.end());
  std::reverse(best_es.begin(), best_es.end());
 }
 if(best == INF) return std::nullopt;
 return MinimumCostCycle<Cost>{best, std::move(best_vs), std::move(best_es)};
}
// 無向グラフの最小費用閉路。O(n * (m log n))。
template <EdgeRange Es, class Ws>
std::optional<MinimumCostCycle<std::ranges::range_value_t<Ws>>> minimum_cost_cycle_undirected(int n, const Es& es, const Ws& w) {
 using Cost= std::ranges::range_value_t<Ws>;
 namespace internal= minimum_cost_cycle_internal;
 internal::check_input<Cost>(n, es, w);
 const int m= (int)es.size();
 if(m == 0 || n == 0) return std::nullopt;
 const Cost INF= std::numeric_limits<Cost>::max();
 const auto csr= adjacency_arc(n, es, Dir::both);
 using Item= std::pair<Cost, int>;
 std::vector<Cost> dist(n);
 std::vector<int> par_e(n), seen(n, -1), va, ea;
 std::vector<int> best_vs, best_es;
 int stamp= 0;
 Cost best= INF;
 for(int r= 0; r < n; ++r) {
  std::fill(dist.begin() + r, dist.end(), INF), dist[r]= 0, par_e[r]= -1;
  std::priority_queue<Item, std::vector<Item>, std::greater<Item>> pq;
  pq.push({Cost(0), r});
  while(!pq.empty()) {
   const auto [d, v]= pq.top();
   pq.pop();
   if(d != dist[v]) continue;
   for(const Arc a: csr[v]) {
    if(a.to < r) continue;
    const Cost nd= d + w[a.id];
    if(nd < dist[a.to]) dist[a.to]= nd, par_e[a.to]= a.id, pq.push({nd, a.to});
   }
  }
  // 最短路の木の辺でない辺 e = (a, b) を 1 本足す。木の道 r -> a と r -> b が共有する先頭を切り、e を足して閉路にする。
  int best_e= -1;
  Cost best_cand= INF;
  for(int e= 0; e < m; ++e) {
   const int a= (int)es[e][0], b= (int)es[e][1];
   if(a < r || b < r) continue;
   if(par_e[a] == e || par_e[b] == e) continue;  // 同じ辺を往復しない
   if(dist[a] == INF || dist[b] == INF) continue;
   const Cost cand= dist[a] + dist[b] + w[e];
   if(cand < best_cand) best_cand= cand, best_e= e;
  }
  if(best_e < 0 || best_cand >= best) continue;
  best= best_cand;
  const int a= (int)es[best_e][0], b= (int)es[best_e][1];
  ++stamp;
  int x= a;
  seen[x]= stamp;
  while(x != r) {
   const int p= par_e[x];
   assert(p >= 0);
   x= (int)es[p][0] ^ (int)es[p][1] ^ x, seen[x]= stamp;
  }
  int c= b;
  while(seen[c] != stamp) {
   const int p= par_e[c];
   assert(p >= 0);
   c= (int)es[p][0] ^ (int)es[p][1] ^ c;
  }
  va.clear(), ea.clear();
  x= a;
  while(x != c) {
   va.push_back(x), ea.push_back(par_e[x]);
   x= (int)es[par_e[x]][0] ^ (int)es[par_e[x]][1] ^ x;
  }
  va.push_back(c);
  std::reverse(va.begin(), va.end()), std::reverse(ea.begin(), ea.end());
  ea.push_back(best_e), va.push_back(b);
  x= b;
  while(x != c) {
   ea.push_back(par_e[x]);
   x= (int)es[par_e[x]][0] ^ (int)es[par_e[x]][1] ^ x;
   va.push_back(x);
  }
  best_vs= va, best_es= ea;
 }
 if(best == INF) return std::nullopt;
 return MinimumCostCycle<Cost>{best, std::move(best_vs), std::move(best_es)};
}
