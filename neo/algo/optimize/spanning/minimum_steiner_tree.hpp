#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <limits>
#include <ranges>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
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
// K = terminals の数として、状態が 2^K n 個、分割の列挙が全体で 3^K 通り。緩めは n が小さいのでヒープを使わない
// O(n^2 + m) の Dijkstra で行う。O(3^K n + 2^K (n^2 + m))。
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
 std::vector<int> off(n + 1, 0), to(2 * m), eid(2 * m);
 for(int i= 0; i < m; ++i) {
  const auto& [u, v]= es[i];
  ++off[u + 1], ++off[v + 1];
 }
 for(int v= 0; v < n; ++v) off[v + 1]+= off[v];
 {
  std::vector<int> it(off.begin(), off.end() - 1);
  for(int i= 0; i < m; ++i) {
   const auto& [u, v]= es[i];
   to[it[u]]= v, eid[it[u]++]= i;
   to[it[v]]= u, eid[it[v]++]= i;
  }
 }
 const int full= (1 << k) - 1;
 const size_t sz= (size_t)(full + 1) * n;
 std::vector<W> dp(sz, INF);
 // 復元用。(split, -1) なら S を split と S ^ split に分けた、(頂点, 辺) なら辺で来た。
 std::vector<int> pa(sz, -1), pb(sz, -1);
 std::vector<char> done(n, 0);
 for(int S= 1; S <= full; ++S) {
  W* d= &dp[(size_t)S * n];
  int* sa= &pa[(size_t)S * n];
  int* sb= &pb[(size_t)S * n];
  if((S & (S - 1)) == 0) {
   d[terminals[__builtin_ctz((unsigned)S)]]= W(0);
  } else {
   // 最小のビットを含む側を A に固定する。
   const int lsb= S & -S, rest= S ^ lsb;
   for(int t= rest;; t= (t - 1) & rest) {
    const int A= t | lsb;
    const W* da= &dp[(size_t)A * n];
    const W* db= &dp[(size_t)(S ^ A) * n];
    for(int x= 0; x < n; ++x) {
     if(da[x] == INF || db[x] == INF) continue;
     const W c= da[x] + db[x];
     if(c < d[x]) d[x]= c, sa[x]= A, sb[x]= -1;
    }
    if(t == 0) break;
   }
  }
  // 多始点の Dijkstra (n が小さいのでヒープを使わない)。
  std::fill(done.begin(), done.end(), 0);
  for(int it= 0; it < n; ++it) {
   int bv= -1;
   W bd= INF;
   for(int x= 0; x < n; ++x)
    if(!done[x] && d[x] < bd) bd= d[x], bv= x;
   if(bv < 0) break;
   done[bv]= 1;
   for(int e= off[bv]; e < off[bv + 1]; ++e) {
    const W nd= d[bv] + w[eid[e]];
    if(nd < d[to[e]]) d[to[e]]= nd, sa[to[e]]= bv, sb[to[e]]= eid[e];
   }
  }
 }
 const W* dfull= &dp[(size_t)full * n];
 int best= 0;
 for(int x= 1; x < n; ++x)
  if(dfull[x] < dfull[best]) best= x;
 std::vector<char> used(m, 0);
 std::vector<std::pair<int, int>> stk{{full, best}};
 while(!stk.empty()) {
  const auto [S, r]= stk.back();
  stk.pop_back();
  const size_t idx= (size_t)S * n + r;
  const int a= pa[idx], b= pb[idx];
  if(a < 0) continue;  // 1 個の terminal の基点
  if(b < 0) stk.push_back({a, r}), stk.push_back({S ^ a, r});
  else used[b]= 1, stk.push_back({S, a});
 }
 std::vector<int> chosen;
 W sum= W(0);
 for(int i= 0; i < m; ++i)
  if(used[i]) chosen.push_back(i), sum+= w[i];
 return {sum, chosen};
}
