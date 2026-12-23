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
// 頂点の状態。char の配列に書くと、GCC はほかの配列の先頭も読み直すので、別の型にする。
enum class State : unsigned char { unseen, on_path, done };
template <bool UNDIRECTED> std::optional<Cycle> search(const CSR<Arc>& g) {
 struct Parent {
  int v, next;  // 道の上の親と、そこで次に見る g.dat の位置。子へ進んだ辺は g.dat[next - 1]
 };
 const int n= g.size();
 std::vector<State> state(n, State::unseen);
 std::vector<Parent> st;  // いまの頂点より上の道
 st.reserve(n);
 const int* const start= g.start.data();
 const Arc* const dat= g.dat.data();
 for(int s= 0; s < n; ++s) {
  if(state[s] != State::unseen) continue;
  state[s]= State::on_path;
  int v= s, from= -1, next= start[s], end= start[s + 1];  // いまの頂点と、来た辺の番号と、まだ見ていない辺の範囲
  while(true) {
   if(next == end) {
    state[v]= State::done;
    if(st.empty()) break;
    v= st.back().v, next= st.back().next, end= start[v + 1], st.pop_back();
    if constexpr(UNDIRECTED) from= st.empty() ? -1 : dat[st.back().next - 1].id;
    continue;
   }
   const Arc a= dat[next++];
   if constexpr(UNDIRECTED)
    if(a.id == from) continue;
   const State t= state[a.to];
   if(t == State::done) continue;
   if(t == State::on_path) {
    Cycle c;
    int k= int(st.size());
    if(a.to != v) do
      --k;
     while(st[k].v != a.to);
    for(int i= k; i < int(st.size()); ++i) c.vertex.push_back(st[i].v), c.edge.push_back(dat[st[i].next - 1].id);
    c.vertex.push_back(v), c.edge.push_back(a.id);
    return c;
   }
   state[a.to]= State::on_path, st.push_back({v, next});
   v= a.to, from= a.id, next= start[v], end= start[v + 1];
  }
 }
 return std::nullopt;
}
}  // namespace find_cycle_internal
template <EdgeRange Es> std::optional<Cycle> find_cycle_directed(int n, const Es& es) { return find_cycle_internal::search<false>(adjacency_arc(n, es, Dir::forward)); }
template <EdgeRange Es> std::optional<Cycle> find_cycle_undirected(int n, const Es& es) { return find_cycle_internal::search<true>(adjacency_arc(n, es, Dir::both)); }
