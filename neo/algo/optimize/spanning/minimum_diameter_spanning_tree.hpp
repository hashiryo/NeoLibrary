#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <functional>
#include <limits>
#include <queue>
#include <ranges>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 最小直径全域木。連結な無向グラフ (頂点 n 個、辺の並び es、辺の番号で引く重み w) を受け、直径が最小の全域木を返す。
// 返すのは {直径, 木に含まれる辺の番号 (n - 1 本)}。辺は要素を構造化束縛で 2 つの端点に分けられる並びなら何でもよい
// (EdgeRange)。多重辺、自己ループ (使わない)、重み 0 の辺があってよい。重みは 0 以上で、距離が w の要素の型に収まること。
// n が 1 なら {0, {}}。
//
// 最小直径の全域木は、グラフの「絶対中心」(辺の上にあってもよい点で、そこからの最大距離が最小の点) からの最短路木に
// なる (Hakimi)。絶対中心は、頂点の上にあるか、辺の上の点にある。辺 (u, v) の上の点で u から x の点から i への距離は
// min(D[u][i] + x, D[v][i] + w - x) (D は全頂点からの Dijkstra) なので、x を動かすと各 i の距離は折れ線になる。
// i が u 側を好むのは 2x <= D[v][i] + w - D[u][i] のときなので、この値の昇順に並べると、各 x について u 側を好む頂点は
// 後ろの一区間になる。区間の切れ目ごとに、両側の最大が釣り合う x を取り、偏心の最小を選ぶ。x は半分の値が出るので 2 倍で持つ。
// 中心が決まったら、その辺を入れて、各頂点を近い側の最短路木につなぐ。中心が頂点なら、その頂点からの最短路木にする。
// 直径は、作った木の上で 2 回の幅優先で出し直す (整数になる)。
// 手間は O(n m log n + m n log n)。
template <EdgeRange Es, class Ws>
std::pair<std::ranges::range_value_t<Ws>, std::vector<int>> minimum_diameter_spanning_tree(int n, const Es& es, const Ws& w) {
 using W= std::ranges::range_value_t<Ws>;
 assert(es.size() == w.size());
 const int m= (int)es.size();
 for(int i= 0; i < m; ++i) {
  const auto& [u, v]= es[i];
  assert(0 <= u && u < n && 0 <= v && v < n);
 }
 if(n == 1) return {W(0), {}};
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
 // s からの距離と、入ってきた辺。
 auto dijkstra= [&](int s, std::vector<W>& d, std::vector<int>& pe) {
  d.assign(n, INF), pe.assign(n, -1);
  using P= std::pair<W, int>;
  std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
  d[s]= W(0), pq.emplace(W(0), s);
  while(!pq.empty()) {
   const auto [dv, v]= pq.top();
   pq.pop();
   if(dv != d[v]) continue;
   for(int e= off[v]; e < off[v + 1]; ++e) {
    const W nd= dv + w[eid[e]];
    if(nd < d[to[e]]) d[to[e]]= nd, pe[to[e]]= eid[e], pq.emplace(nd, to[e]);
   }
  }
 };
 std::vector<std::vector<W>> D(n);
 {
  std::vector<int> pe;
  for(int v= 0; v < n; ++v) dijkstra(v, D[v], pe);
 }
 // 中心を探す。ecc2 は偏心の 2 倍。
 W best2= INF;
 int best_edge= -1, best_v= 0;
 W best_x2= 0;
 for(int v= 0; v < n; ++v) {
  W e= 0;
  for(int i= 0; i < n; ++i) e= std::max(e, D[v][i]);
  if(2 * e < best2) best2= 2 * e, best_edge= -1, best_v= v, best_x2= 0;
 }
 std::vector<int> ord(n);
 std::vector<W> sufA(n + 1), preC(n + 1);
 std::vector<char> hasA(n + 1), hasC(n + 1);
 for(int e= 0; e < m; ++e) {
  const auto& [u, v]= es[e];
  const W ww= w[e];
  if(D[u][v] == INF) continue;
  for(int i= 0; i < n; ++i) ord[i]= i;
  // t_i = D[v][i] + w - D[u][i] の昇順。
  std::sort(ord.begin(), ord.end(), [&](int x, int y) { return D[v][x] + ww - D[u][x] < D[v][y] + ww - D[u][y]; });
  hasA[n]= 0, sufA[n]= W(0);
  for(int k= n - 1; k >= 0; --k) {
   if(D[u][ord[k]] == INF) hasA[k]= hasA[k + 1], sufA[k]= sufA[k + 1];
   else hasA[k]= 1, sufA[k]= hasA[k + 1] ? std::max(sufA[k + 1], D[u][ord[k]]) : D[u][ord[k]];
  }
  hasC[0]= 0, preC[0]= W(0);
  for(int k= 0; k < n; ++k) {
   if(D[v][ord[k]] == INF) hasC[k + 1]= hasC[k], preC[k + 1]= preC[k];
   else hasC[k + 1]= 1, preC[k + 1]= hasC[k] ? std::max(preC[k], D[v][ord[k]] + ww) : D[v][ord[k]] + ww;
  }
  for(int k= 0; k <= n; ++k) {
   const bool fa= hasA[k], fc= hasC[k];
   const W A= sufA[k], C= preC[k];
   W x2;
   if(!fa) x2= 0;             // u 側を好む頂点が無い
   else if(!fc) x2= 2 * ww;   // v 側を好む頂点が無い
   else x2= C > A ? C - A : W(0);
   x2= std::clamp(x2, W(0), 2 * ww);
   W e2= 0;
   bool any= false;
   if(fa) e2= 2 * A + x2, any= true;
   if(fc) {
    const W c2= 2 * C - x2;
    e2= any ? std::max(e2, c2) : c2, any= true;
   }
   if(!any) continue;
   if(e2 < best2) best2= e2, best_edge= e, best_x2= x2;
  }
 }
 // 木を組む。
 std::vector<int> chosen, pe;
 if(best_edge == -1) {
  std::vector<W> d;
  dijkstra(best_v, d, pe);
  for(int i= 0; i < n; ++i)
   if(i != best_v) chosen.push_back(pe[i]);
 } else {
  const auto& [u, v]= es[best_edge];
  const W ww= w[best_edge];
  std::vector<W> du, dv;
  std::vector<int> pu, pv;
  dijkstra(u, du, pu), dijkstra(v, dv, pv);
  chosen.push_back(best_edge);
  for(int i= 0; i < n; ++i) {
   if(i == u || i == v) continue;
   const bool left= 2 * du[i] + best_x2 <= 2 * dv[i] + 2 * ww - best_x2;
   chosen.push_back(left ? pu[i] : pv[i]);
  }
 }
 // 直径を木の上で出し直す。
 std::vector<int> th(n, -1), tn(2 * (n - 1)), tt(2 * (n - 1));
 std::vector<W> tw(2 * (n - 1));
 for(int i= 0; i < (int)chosen.size(); ++i) {
  const int e= chosen[i];
  const auto& [a, b]= es[e];
  tt[2 * i]= b, tw[2 * i]= w[e], tn[2 * i]= th[a], th[a]= 2 * i;
  tt[2 * i + 1]= a, tw[2 * i + 1]= w[e], tn[2 * i + 1]= th[b], th[b]= 2 * i + 1;
 }
 auto far= [&](int s, W& out) {
  std::vector<W> d(n, INF);
  std::vector<int> q{s};
  d[s]= W(0);
  int p= s;
  for(size_t qi= 0; qi < q.size(); ++qi) {
   const int x= q[qi];
   if(d[x] > d[p]) p= x;
   for(int e= th[x]; e != -1; e= tn[e])
    if(d[tt[e]] == INF) d[tt[e]]= d[x] + tw[e], q.push_back(tt[e]);
  }
  out= d[p];
  return p;
 };
 W tmp, diam;
 const int p0= far(0, tmp);
 far(p0, diam);
 return {diam, chosen};
}
