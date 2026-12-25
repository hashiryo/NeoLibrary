#pragma once
#include <optional>
#include <vector>
#include "neo/algo/decide/graph/find_cycle.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/graph/adjacency.hpp"
// 無向グラフ (n 頂点、辺の並び es) の奇数長の閉路を 1 つ返す。閉路が無ければ std::nullopt。
// 辺 i は es[i] の 2 頂点を結ぶ。返す Cycle は find_cycle.hpp と同じ形で、vertex と edge の長さ k は奇数、
// vertex の頂点は相異なり、vertex[i] から vertex[(i + 1) % k] へ辺 edge[i] で進む。
// 自己ループは長さ 1 の閉路、同じ 2 頂点を結ぶ 2 本の辺は長さ 2 (偶数なので奇数長の閉路にはしない)。
// 多重辺と自己ループがあってよい。幅優先探索で根からの深さの偶奇で 2 色に塗り、辺の両端の色が同じになったら、
// その辺と幅優先木の道を合わせて閉路にする。木の道は偶数長なので、辺を 1 本足すと奇数長になる。O(n + m)。
template <EdgeRange Es> std::optional<Cycle> find_odd_cycle(int n, const Es& es) {
 const CSR<Arc> g= adjacency_arc(n, es, Dir::both);
 std::vector<int> depth(n, -1), par_v(n, -1), par_e(n, -1), q(n);
 int head= 0, tail= 0;
 for(int root= 0; root < n; ++root) {
  if(depth[root] >= 0) continue;
  depth[root]= 0, q[tail++]= root;
  while(head < tail) {
   const int u= q[head++];
   const int du= depth[u];
   for(const Arc arc: g[u]) {
    const int v= arc.to;
    if(depth[v] < 0) {
     depth[v]= du + 1, par_v[v]= u, par_e[v]= arc.id, q[tail++]= v;
     continue;
    }
    if((depth[v] & 1) != (du & 1)) continue;
    // 辺 (u, v) の両端の色が同じ。木の道 u -> lca -> v にこの辺を足すと奇数長の閉路になる。
    std::vector<int> up_v, up_e, down_v, down_e;
    int a= u, b= v;
    while(depth[a] > depth[b]) up_v.push_back(a), up_e.push_back(par_e[a]), a= par_v[a];
    while(depth[b] > depth[a]) down_v.push_back(b), down_e.push_back(par_e[b]), b= par_v[b];
    while(a != b) {
     up_v.push_back(a), up_e.push_back(par_e[a]), a= par_v[a];
     down_v.push_back(b), down_e.push_back(par_e[b]), b= par_v[b];
    }
    up_v.push_back(a);
    Cycle c;
    c.vertex.reserve(up_v.size() + down_v.size());
    c.edge.reserve(up_v.size() + down_v.size());
    for(const int x: up_v) c.vertex.push_back(x);
    for(int i= int(down_v.size()) - 1; i >= 0; --i) c.vertex.push_back(down_v[i]);
    for(const int e: up_e) c.edge.push_back(e);
    for(int i= int(down_e.size()) - 1; i >= 0; --i) c.edge.push_back(down_e[i]);
    c.edge.push_back(arc.id);
    return c;
   }
  }
 }
 return std::nullopt;
}
