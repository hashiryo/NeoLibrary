#pragma once
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/ds/hash/HashMap.hpp"
// 無向グラフの直並列の縮約の列。次の 3 つだけを行う。
//   peel:     次数 1 の頂点を、その 1 本の辺とともに外す。
//   series:   次数 2 の頂点を外し、その 2 本の辺を、残った 2 つの隣を結ぶ 1 本の辺にする。
//   parallel: 同じ 2 頂点を結ぶ 2 本の辺を 1 本にまとめる。
// すべての辺が縮めば木幅 2 以下で、途中で縮まなくなれば (次数 3 以上の頂点だけが残れば) nullopt。
// 次数 2 以下の頂点が無く、多重辺も無いグラフは木幅 3 以上 (直並列でない)。
//
// 縮約の列は、辺の番号で書く。元の辺は 0 から m - 1 までで、series と parallel が作る辺の番号は m から
// 順に振る。呼ぶ側は、列の順に辺をたどりながら、辺ごとの関数 (流量に対する費用など) を合成する。
//   peel(v, e):      v は e の端点で、v の次数は 1。e の逆の端点を u とすると、u の次数が 1 減る。
//   series(v, e0, e1): v は e0 と e1 の端点で、v の次数は 2。e0 の v でない側を a、e1 の v でない側を b と
//                    すると、out は a と b を結ぶ辺になる。a と b は異なる (多重辺は先にまとめてある)。
//   parallel(e0, e1):  e0 と e1 は同じ 2 頂点を結ぶ。out は同じ 2 頂点を結ぶ辺になる。
// 呼ぶ側が辺の向きを持つなら、out の向きは自分で決めてよい (series なら a から b か b から a、
// parallel なら e0 の向きにそろえる、など)。
//
// 自己ループは木幅に効かないので縮約では無視する (辺の番号は詰めない)。値に効く呼ぶ側は、先に自分で
// 始末する。頂点が 0 個なら空の列を返す。連結でなくてもよい。次数 0 の頂点は列に現れない。
// 中は、次数と隣の辺のリストを持ち、次数が 2 以下になった頂点を積んで順に処理する。多重辺は、2 頂点の
// 組から辺の番号へのハッシュで見て、辺を作るときにその場でまとめる。次数は減るだけなので、各頂点は
// 高々 3 回しか積まれない。頂点と辺の数の和に比例する時間 (ハッシュの期待値) で動く。
struct SeriesParallelReduction {
 struct Step {
  unsigned char kind;  // 0: peel、1: series、2: parallel
  int v;               // peel と series で外す頂点。parallel では -1
  int e[2];            // peel は e[0] だけ、series と parallel は 2 本
  int out;             // series と parallel が作る辺の番号。peel では -1
 };
 int n;                // 頂点の数
 int m;                // 元の辺の数
 std::vector<Step> steps;
};
namespace series_parallel_internal {
inline std::uint64_t pair_key(int a, int b) {
 if(a > b) std::swap(a, b);
 return (std::uint64_t(a) << 32) | std::uint32_t(b);
}
}  // namespace series_parallel_internal
template <EdgeRange Es> inline std::optional<SeriesParallelReduction> series_parallel_reduction(int n, const Es& es) {
 using namespace series_parallel_internal;
 assert(n >= 0);
 const int m= (int)es.size();
 SeriesParallelReduction res{n, m, {}};
 res.steps.reserve(2 * std::size_t(m));
 std::vector<std::array<int, 2>> ep(m);
 std::vector<char> alive(m, 1);
 std::vector<int> deg(n, 0);
 std::vector<std::vector<int>> adj(n);
 std::vector<char> removed(n, 0);
 HashMap<int> pair_edge;
 auto add_edge= [&](int a, int b) {
  const int e= (int)ep.size();
  ep.push_back({a, b}), alive.push_back(1);
  adj[a].push_back(e), adj[b].push_back(e), ++deg[a], ++deg[b];
  return e;
 };
 auto remove_edge= [&](int e) {
  alive[e]= 0;
  const auto [a, b]= ep[e];
  --deg[a], --deg[b];
  pair_edge.erase(pair_key(a, b));
 };
 // e0 と e1 (同じ 2 頂点を結ぶ) を 1 本にまとめる。
 auto merge_parallel= [&](int e0, int e1) {
  const int out= add_edge(ep[e0][0], ep[e0][1]);
  remove_edge(e0), remove_edge(e1);
  pair_edge.set(pair_key(ep[out][0], ep[out][1]), out);
  res.steps.push_back({2, -1, {e0, e1}, out});
 };
 // 元の辺を入れる。多重辺はその場でまとめる。
 for(int i= 0; i < m; ++i) {
  const auto& [a0, b0]= es[i];
  const int a= a0, b= b0;
  assert(0 <= a && a < n && 0 <= b && b < n);
  ep[i]= {a, b};
  if(a == b) {  // 自己ループは縮約では無視する
   alive[i]= 0;
   continue;
  }
  adj[a].push_back(i), adj[b].push_back(i), ++deg[a], ++deg[b];
  const auto k= pair_key(a, b);
  if(const int j= pair_edge.get(k, -1); j >= 0) merge_parallel(j, i);
  else pair_edge.set(k, i);
 }
 std::vector<int> st;
 st.reserve(n);
 for(int v= 0; v < n; ++v)
  if(deg[v] <= 2) st.push_back(v);
 while(!st.empty()) {
  const int v= st.back();
  st.pop_back();
  if(removed[v] || deg[v] > 2) continue;
  if(deg[v] == 0) {
   removed[v]= 1;
   continue;
  }
  // 隣の辺のリストから、消えた辺を詰め直す。
  std::vector<int>& av= adj[v];
  std::size_t w= 0;
  for(int e: av)
   if(alive[e]) av[w++]= e;
  av.resize(w);
  assert((int)w == deg[v]);
  if(deg[v] == 1) {
   const int e= av[0], u= ep[e][0] == v ? ep[e][1] : ep[e][0];
   res.steps.push_back({0, v, {e, -1}, -1});
   remove_edge(e), removed[v]= 1;
   if(!removed[u] && deg[u] <= 2) st.push_back(u);
  } else {
   const int e0= av[0], e1= av[1];
   const int a= ep[e0][0] == v ? ep[e0][1] : ep[e0][0];
   const int b= ep[e1][0] == v ? ep[e1][1] : ep[e1][0];
   assert(a != b);
   const int out= (int)ep.size();
   res.steps.push_back({1, v, {e0, e1}, out});
   add_edge(a, b);
   remove_edge(e0), remove_edge(e1), removed[v]= 1;
   if(const auto k= pair_key(a, b); pair_edge.contains(k)) merge_parallel(pair_edge.get(k), out);
   else pair_edge.set(k, out);
   if(!removed[a] && deg[a] <= 2) st.push_back(a);
   if(!removed[b] && deg[b] <= 2) st.push_back(b);
  }
 }
 for(char x: alive)
  if(x) return std::nullopt;
 return res;
}
