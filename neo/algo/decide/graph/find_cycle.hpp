#pragma once
// 閉路を 1 つ返す。頂点は 0 から n - 1、辺は es の番号で返す。多重辺、自己ループがあってよい。閉路が無ければ std::nullopt。
//   find_cycle_directed(n, es)   辺 i は es[i] の [0] から [1] へ向かう。
//   find_cycle_undirected(n, es) 無向。同じ辺を往復するだけのものは閉路にしない (多重辺の 2 本は長さ 2 の閉路)。
// 深さ優先でたどり、いま道の上にある頂点へ戻る辺を見つけたら、その頂点からの道と戻る辺を返して打ち切る。O(n + m)。
// 無向で除くのは来た辺だけでよい。訪問を終えた頂点との間に辺があれば、その頂点をたどっている間に閉路を返しているので。
#include <optional>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/graph/adjacency.hpp"
struct Cycle {
 std::vector<int> vertex;  // 長さ k。vertex[i] から vertex[(i + 1) % k] へ辺 edge[i] で進む。頂点は相異なる
 std::vector<int> edge;    // 長さ k。辺の番号
};
namespace find_cycle_internal {
template <bool UNDIRECTED> std::optional<Cycle> search(const CSR<Arc>& g) {
 struct Frame {
  int v, from;    // 頂点と、そこへ来た辺の番号
  int next, end;  // g.dat のまだ見ていない範囲
 };
 const int n= g.size();
 std::vector<char> state(n, 0);  // 0 未訪問、1 道の上、2 済み
 std::vector<Frame> st;
 st.reserve(n);
 for(int s= 0; s < n; ++s) {
  if(state[s]) continue;
  state[s]= 1, st.push_back({s, -1, g.start[s], g.start[s + 1]});
  while(!st.empty()) {
   Frame& f= st.back();
   if(f.next == f.end) {
    state[f.v]= 2, st.pop_back();
    continue;
   }
   const Arc a= g.dat[f.next++];
   if constexpr(UNDIRECTED)
    if(a.id == f.from) continue;
   if(state[a.to] == 2) continue;
   if(state[a.to] == 1) {
    int k= int(st.size()) - 1;
    while(st[k].v != a.to) --k;
    Cycle c;
    for(int i= k; i < int(st.size()); ++i) c.vertex.push_back(st[i].v);
    for(int i= k + 1; i < int(st.size()); ++i) c.edge.push_back(st[i].from);
    c.edge.push_back(a.id);
    return c;
   }
   state[a.to]= 1, st.push_back({a.to, a.id, g.start[a.to], g.start[a.to + 1]});
  }
 }
 return std::nullopt;
}
}  // namespace find_cycle_internal
template <EdgeRange Es> std::optional<Cycle> find_cycle_directed(int n, const Es& es) { return find_cycle_internal::search<false>(adjacency_arc(n, es, Dir::forward)); }
template <EdgeRange Es> std::optional<Cycle> find_cycle_undirected(int n, const Es& es) { return find_cycle_internal::search<true>(adjacency_arc(n, es, Dir::both)); }
