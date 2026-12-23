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
#include "neo/base/core/graph/adjacency.hpp"
// 最小直径全域木。連結な無向グラフ (頂点 n 個、辺の並び es、辺の番号で引く重み w) を受け、直径が最小の全域木を返す。
// 返すのは {直径, 木に含まれる辺の番号 (n - 1 本)}。辺は要素を構造化束縛で 2 つの端点に分けられる並びなら何でもよい
// (EdgeRange)。多重辺、自己ループ (使わない)、重み 0 の辺があってよい。重みは 0 以上で、距離が w の要素の型に収まること。
// n が 1 なら {0, {}}。
//
// 最小直径の全域木は、グラフの「絶対中心」(辺の上にあってもよい点で、そこからの最大距離が最小の点) からの最短路木になる (Hakimi)。
// 辺 (u, v) の上で u から x の点から頂点 s への距離は min(d(u, s) + x, d(v, s) + w - x)。頂点を d(u, s) の遠い順に見て、d(v, s) がそれまでの最大を超えるたびに、
// 両側の最大が釣り合う x が候補になる (Kariv と Hakimi)。x は半分の値になることがあるので、2 倍で持つ。
// 全頂点の組の距離は、ふつうは要らない。いくつかの頂点だけを見て中心を求め、全頂点がその半径に入れば、それが答えになる。入らない頂点があれば、
// いちばん遠い頂点を見る頂点に足してやり直す。LIMIT 個で決まらなければ、全頂点を見る。手間は、決まれば LIMIT 回ほどの Dijkstra、決まらなければ O(n m log n)。
// 中心が決まったら、その辺を入れて、各頂点を近い側の最短路木につなぐ。中心が頂点なら、その頂点からの最短路木にする。
// 直径は、作った木の上で 2 回の幅優先で出し直す (整数になる)。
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
 const CSR<Arc> csr= adjacency_arc(n, es, Dir::both);
 const auto ends= [](const auto& e) {
  const auto& [u, v]= e;
  return std::pair<int, int>(u, v);
 };
 // s からの距離、入ってきた辺、近い順に並べた頂点。
 struct Row {
  std::vector<W> d;
  std::vector<int> pe, order;
 };
 std::vector<Row> memo(n);
 auto dijkstra= [&](int s) -> const Row& {
  auto& [d, pe, order]= memo[s];
  if(!d.empty()) return memo[s];
  d.assign(n, INF), pe.assign(n, -1), order.reserve(n);
  using P= std::pair<W, int>;
  std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
  d[s]= W(0), pq.emplace(W(0), s);
  while(!pq.empty()) {
   const auto [dv, v]= pq.top();
   pq.pop();
   if(dv != d[v]) continue;
   order.push_back(v);
   for(int e= csr.start[v]; e < csr.start[v + 1]; ++e) {
    const Arc a= csr.dat[e];
    const W nd= dv + w[a.id];
    if(nd < d[a.to]) d[a.to]= nd, pe[a.to]= a.id, pq.emplace(nd, a.to);
   }
  }
  assert(int(order.size()) == n);  // 連結
  return memo[s];
 };
 // 中心の偏心の 2 倍、中心のある辺 (頂点なら -1)、その頂点、辺の u の側から中心までの長さの 2 倍。
 struct Center {
  W ecc2;
  int e, v;
  W x2;
 };
 // 見る頂点が k 個のときの中心。A[u K + j] は頂点 u から j 番目の見る頂点への距離、ord[u K + i] は u から i 番目に遠い見る頂点の番号。
 const auto center= [&](const std::vector<W>& A, const std::vector<int>& ord, std::size_t K, int k) {
  Center best{INF, -1, 0, W(0)};
  for(int u= 0; u < n; ++u)
   if(const W e= 2 * A[u * K + ord[u * K]]; e < best.ecc2) best= {e, -1, u, W(0)};
  for(int e= 0; e < m; ++e) {
   const auto& [u, v]= es[e];
   const W *a= A.data() + u * K, *b= A.data() + v * K, ww= w[e];
   const int* o= ord.data() + u * K;
   W right= b[o[0]];
   for(int i= 1; i < k && right + ww < best.ecc2; ++i)
    if(const int j= o[i]; b[j] > right) {
     if(const W c= a[j] + right + ww; c < best.ecc2) best= {c, e, 0, right + ww - a[j]};
     right= b[j];
    }
  }
  return best;
 };
 constexpr int LIMIT= 32;
 Center best;
 {
  std::vector<W> A(std::size_t(n) * LIMIT);
  std::vector<int> ord(std::size_t(n) * LIMIT);
  int far= 0;  // 次に見る頂点
  for(int k= 0; far != -1 && k < LIMIT; ++k) {
   const Row& r= dijkstra(far);
   for(int u= 0; u < n; ++u) {
    W* const a= A.data() + std::size_t(u) * LIMIT;
    int *const o= ord.data() + std::size_t(u) * LIMIT, i= k;
    a[k]= r.d[u];
    for(; i && a[o[i - 1]] < a[k]; --i) o[i]= o[i - 1];
    o[i]= k;
   }
   best= center(A, ord, LIMIT, k + 1);
   // 中心からの距離がいちばん遠い頂点。
   W mx= best.ecc2;
   far= -1;
   const int e= best.e;
   const Row &p= dijkstra(e < 0 ? best.v : ends(es[e]).first), &q= e < 0 ? p : dijkstra(ends(es[e]).second);
   const W rest= e < 0 ? W(0) : 2 * w[e] - best.x2;
   for(int i= 0; i < n; ++i)
    if(const W c= std::min(2 * p.d[i] + best.x2, 2 * q.d[i] + rest); c > mx) mx= c, far= i;
  }
  if(far != -1) {
   const std::size_t K= std::size_t(n);
   A.resize(K * K), ord.resize(K * K);
   for(int u= 0; u < n; ++u) {
    const Row& r= dijkstra(u);
    std::copy(r.d.begin(), r.d.end(), A.begin() + u * K), std::reverse_copy(r.order.begin(), r.order.end(), ord.begin() + u * K);
   }
   best= center(A, ord, K, n);
  }
 }
 // 木を組む。
 std::vector<int> chosen;
 if(best.e == -1) {
  const Row& r= dijkstra(best.v);
  for(int i= 0; i < n; ++i)
   if(i != best.v) chosen.push_back(r.pe[i]);
 } else {
  const auto& [u, v]= es[best.e];
  const Row &p= dijkstra(u), &q= dijkstra(v);
  chosen.push_back(best.e);
  for(int i= 0; i < n; ++i) {
   if(i == u || i == v) continue;
   const bool left= 2 * p.d[i] + best.x2 <= 2 * q.d[i] + 2 * w[best.e] - best.x2;
   chosen.push_back(left ? p.pe[i] : q.pe[i]);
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
