#pragma once
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/graph/adjacency.hpp"
// 補グラフの幅優先探索と連結成分分解。
//   complement_graph_components(adj)         ... 補グラフの連結成分。頂点ごとの成分の番号 (0 から、最小の頂点の順) を返す。
//   complement_bfs(adj, sources)             ... 補グラフで、sources の各頂点からの最短距離。届かない頂点は -1。
// adj は元のグラフの無向隣接 (adjacency_vertex(n, es, Dir::both) の結果)。辺の並び es を受ける版は、その中で組んでから呼ぶ。
// 計測区間の外で隣接を組んでおきたいときは CSR<int> を受ける版を呼ぶ。元のグラフの辺は単純でなくてもよい
// (隣接の有無だけを見るので、多重辺は無視され、自己ループは補グラフの辺にしない)。
// 未訪問の頂点を双方向リストに持ち、幅優先探索の各頂点 u で元のグラフの隣に印を付けてからリストを 1 回なめる。
// 印の付いていない頂点は補グラフで u の隣なので、リストから外して待ち行列に入れる。1 頂点をリストから外す回数は N 回、
// 飛ばす回数は元の辺の本数の 2 倍までなので、O(N + M)。
namespace complement_bfs_internal {
// label[v] >= 0 の頂点を始点として待ち行列に積む。補グラフの辺で u から新しく w を訪れたら label[w] = child(label[u])。
// queue が尽きたあと、restart が真なら label が -1 の頂点が残る間、最小の頂点 s から探索をやり直して label[s] = root(s)。
template <class Child, class Root>
void run(int n, const CSR<int>& adj, std::vector<int>& label, bool restart, Child child, Root root) {
 std::vector<int> nx(n), pv(n);
 for(int i= 0; i < n; ++i) nx[i]= i + 1 < n ? i + 1 : -1, pv[i]= i - 1;
 int first= n ? 0 : -1;
 auto remove= [&](int v) {
  if(pv[v] != -1) nx[pv[v]]= nx[v];
  else first= nx[v];
  if(nx[v] != -1) pv[nx[v]]= pv[v];
 };
 std::vector<int> q;
 q.reserve(n);
 for(int v= 0; v < n; ++v)
  if(label[v] != -1) remove(v), q.push_back(v);
 std::vector<int> mark(n, -1);
 int stamp= 0;
 std::size_t qi= 0;
 for(;;) {
  while(qi < q.size()) {
   const int u= q[qi++], nl= child(label[u]);
   ++stamp;
   for(const int t: adj[u]) mark[t]= stamp;
   for(int v= first; v != -1;) {
    const int nv= nx[v];
    if(mark[v] != stamp) {
     label[v]= nl;
     q.push_back(v);
     remove(v);
    }
    v= nv;
   }
  }
  if(!restart || first == -1) break;
  const int s= first;
  remove(s);
  label[s]= root(s);
  q.push_back(s);
 }
}
}  // namespace complement_bfs_internal
// 補グラフの連結成分。成分の番号は 0 から、その成分の最小の頂点の順に振る。各成分の頂点は番号の順に並ぶ。
inline std::vector<int> complement_graph_components(const CSR<int>& adj) {
 const int n= adj.size();
 std::vector<int> comp(n, -1);
 int k= 0;
 complement_bfs_internal::run(n, adj, comp, true, [](int c) { return c; }, [&](int) { return k++; });
 return comp;
}
template <EdgeRange Es> inline std::vector<int> complement_graph_components(int n, const Es& es) {
 return complement_graph_components(adjacency_vertex(n, es, Dir::both));
}
// 補グラフで、sources の各頂点から各頂点への最短距離。届かない頂点は -1。sources は重複してよい。
inline std::vector<int> complement_bfs(const CSR<int>& adj, const std::vector<int>& sources) {
 const int n= adj.size();
 std::vector<int> dist(n, -1);
 for(const int s: sources) {
  assert(0 <= s && s < n);
  dist[s]= 0;
 }
 complement_bfs_internal::run(n, adj, dist, false, [](int d) { return d + 1; }, [](int) { return 0; });
 return dist;
}
template <EdgeRange Es> inline std::vector<int> complement_bfs(int n, const Es& es, const std::vector<int>& sources) {
 return complement_bfs(adjacency_vertex(n, es, Dir::both), sources);
}
