#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <functional>
#include <limits>
#include <ranges>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/graph/adjacency.hpp"
// 最小 Steiner 木。連結な無向グラフ (頂点 n 個、辺の並び es、辺の番号で引く重み w) と、結ぶべき頂点の並び terminals を受け、
// terminals のどの 2 頂点も連結にする部分グラフのうち、辺の重みの和が最小のものを返す。返すのは {重みの和, 選んだ辺の番号}。
// 辺は要素を構造化束縛で 2 つの端点に分けられる並びなら何でもよい (EdgeRange)。多重辺、自己ループ (使わない)、重み 0 の辺が
// あってよい。重みは 0 以上で、総和が w の要素の型に収まること。terminals の頂点は重複しないこと。
// terminals が 1 個以下なら {0, {}} (辺は要らない)。
//
// Dreyfus-Wagner のビット DP。dp[S][v] を「terminal の集合 S を v で結ぶ部分木の最小重み」とする。
// 1. S が 1 個の terminal t なら dp[{t}][t] = 0、ほかは INF。
// 2. S を空でない 2 つ A と S \ A に分け、同じ v で併せた dp[A][v] + dp[S\A][v] で dp[S][v] を下げる。
//    最小のビットを A の側に固定して、同じ分け方を 2 回見ない。
// 3. そのあと、辺をたどって v を動かす緩め (多始点の Dijkstra) を 1 回行う。
// K = terminals の数として、状態が 2^K n 個、分割の列挙が全体で 3^K 通り。
// n <= DENSE のときは、全頂点間の距離を最初に一度だけ求め、3 を d[v] = min_u (d[u] + dist[u][v]) にする (分岐の無い n^2 の繰り返しで、Dijkstra より軽い)。
// そうでなければ、3 は Dijkstra で行う。O(3^K n + 2^K min(n^2, (m + n) log n))。
// 計算の間は親を覚えない。復元では、たどる集合 (多くて 2K 個) だけ 2 と 3 を親を覚えながら計算し直す。重み 0 の辺があっても、Dijkstra の親は輪にならない。
template <EdgeRange Es, class Ws>
std::pair<std::ranges::range_value_t<Ws>, std::vector<int>> minimum_steiner_tree(int n, const Es& es, const Ws& w, const std::vector<int>& terminals) {
 using W= std::ranges::range_value_t<Ws>;
 assert(es.size() == w.size());
 const int m= (int)es.size(), k= (int)terminals.size();
 for(int i= 0; i < m; ++i) {
  const auto& [u, v]= es[i];
  assert(0 <= u && u < n && 0 <= v && v < n);
 }
 for(int i= 0; i < k; ++i) assert(0 <= terminals[i] && terminals[i] < n);
 if(k <= 1) return {W(0), {}};
 const W INF= std::numeric_limits<W>::max() / 4;
 // 隣接 (行き先, 辺の番号) の CSR。両向きに張る。
 const CSR<Arc> csr= adjacency_arc(n, es, Dir::both);
 const int full= (1 << k) - 1;
 std::vector<W> dp((std::size_t)(full + 1) * n, INF);
 using Item= std::pair<W, int>;
 std::vector<Item> heap;
 heap.reserve(n);
 // d の値を始点の距離とする多始点の Dijkstra。pe を渡すと、緩めた辺の番号と元の頂点を入れる。
 const auto relax= [&](W* d, std::pair<int, int>* pe) {
  heap.clear();
  for(int x= 0; x < n; ++x)
   if(d[x] < INF) heap.emplace_back(d[x], x);
  std::make_heap(heap.begin(), heap.end(), std::greater<Item>{});
  while(!heap.empty()) {
   std::pop_heap(heap.begin(), heap.end(), std::greater<Item>{});
   const auto [dv, v]= heap.back();
   heap.pop_back();
   if(dv != d[v]) continue;
   for(int e= csr.start[v]; e < csr.start[v + 1]; ++e) {
    const Arc a= csr.dat[e];
    const W nd= dv + w[a.id];
    if(nd < d[a.to]) {
     d[a.to]= nd, heap.emplace_back(nd, a.to), std::push_heap(heap.begin(), heap.end(), std::greater<Item>{});
     if(pe) pe[a.to]= {v, a.id};
    }
   }
  }
 };
 // S (2 個以上) を 2 つに分けた値の最小を d に入れる。pa を渡すと、最小を取った分け方の片方を入れる。
 const auto merge= [&](int S, W* __restrict d, int* pa) {
  const int lsb= S & -S, rest= S ^ lsb;
  for(int t= rest;; t= (t - 1) & rest) {
   const int A= t | lsb;
   if(A != S) {
    const W *__restrict da= &dp[(std::size_t)A * n], *__restrict db= &dp[(std::size_t)(S ^ A) * n];
    if(!pa) {
     for(int x= 0; x < n; ++x) d[x]= std::min(d[x], da[x] + db[x]);  // INF + INF はあふれない
    } else {
     for(int x= 0; x < n; ++x)
      if(const W c= da[x] + db[x]; c < d[x]) d[x]= c, pa[x]= A;
    }
   }
   if(t == 0) break;
  }
 };
 constexpr int DENSE= 128;
 std::vector<W> dist, from;  // n <= DENSE なら、全頂点間の距離 (dist[u n + v])
 if(n <= DENSE) {
  dist.assign((std::size_t)n * n, INF), from.resize(n);
  for(int v= 0; v < n; ++v) dist[v * n + v]= W(0);
  for(int e= 0; e < m; ++e) {
   const auto& [u, v]= es[e];
   dist[u * n + v]= std::min(dist[u * n + v], W(w[e])), dist[v * n + u]= std::min(dist[v * n + u], W(w[e]));
  }
  for(int c= 0; c < n; ++c) {
   const W* __restrict row= &dist[(std::size_t)c * n];
   for(int u= 0; u < n; ++u) {
    if(u == c || dist[u * n + c] == INF) continue;
    const W a= dist[u * n + c];
    W* __restrict du= &dist[(std::size_t)u * n];
    for(int v= 0; v < n; ++v) du[v]= std::min(du[v], a + row[v]);
   }
  }
 }
 const auto spread= [&](W* d) {
  std::copy(d, d + n, from.begin());
  for(int u= 0; u < n; ++u) {
   const W a= from[u];
   if(a == INF) continue;
   const W* __restrict row= &dist[(std::size_t)u * n];
   for(int v= 0; v < n; ++v) d[v]= std::min(d[v], a + row[v]);
  }
 };
 for(int S= 1; S <= full; ++S) {
  W* d= &dp[(std::size_t)S * n];
  if((S & (S - 1)) == 0) d[terminals[__builtin_ctz((unsigned)S)]]= W(0);
  else merge(S, d, nullptr);
  if(n <= DENSE) spread(d);
  else relax(d, nullptr);
 }
 const W* dfull= &dp[(std::size_t)full * n];
 int best= 0;
 for(int x= 1; x < n; ++x)
  if(dfull[x] < dfull[best]) best= x;
 std::vector<char> used(m, 0);
 std::vector<std::pair<int, int>> stk{{full, best}};
 std::vector<W> d(n);
 std::vector<int> pa(n);
 std::vector<std::pair<int, int>> pe(n);
 while(!stk.empty()) {
  auto [S, r]= stk.back();
  stk.pop_back();
  std::fill(d.begin(), d.end(), INF), std::fill(pa.begin(), pa.end(), 0), std::fill(pe.begin(), pe.end(), std::pair<int, int>(-1, -1));
  if((S & (S - 1)) == 0) d[terminals[__builtin_ctz((unsigned)S)]]= W(0);
  else merge(S, d.data(), pa.data());
  relax(d.data(), pe.data());
  while(pe[r].first >= 0) used[pe[r].second]= 1, r= pe[r].first;
  if(S & (S - 1)) stk.push_back({pa[r], r}), stk.push_back({S ^ pa[r], r});
 }
 std::vector<int> chosen;
 W sum= W(0);
 for(int i= 0; i < m; ++i)
  if(used[i]) chosen.push_back(i), sum+= w[i];
 return {sum, chosen};
}
