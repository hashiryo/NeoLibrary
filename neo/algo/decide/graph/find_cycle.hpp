#pragma once
// 閉路を 1 つ返す。頂点は 0 から n - 1、辺は es の番号で返す。多重辺、自己ループがあってよい。閉路が無ければ std::nullopt。
//   find_cycle_directed(n, es)   辺 i は es[i] の [0] から [1] へ向かう。
//   find_cycle_undirected(n, es) 無向。同じ辺を往復するだけのものは閉路にしない (多重辺の 2 本は長さ 2 の閉路)。
// どちらも O(n + m)。有向は深さ優先でたどり、いま道の上にある頂点へ戻る辺を見つけたら、その頂点からの道と戻る辺を返して打ち切る。
// 無向は次数 1 の葉を順に削る。隣接を作らず、頂点ごとの次数と隣の頂点の XOR だけで葉の相手が分かる。全部削れれば閉路は無い。
// 残った頂点はどれも 2 本以上の辺を持つので、頂点ごとに 2 本だけ覚え、来た辺と違う方へ進むと閉路に着く。
// 隣接を作る深さ優先より、procon-judge の cycle-detection-undirected で x64 の最大が 42 ms から 26 ms になった。
#include <optional>
#include <ranges>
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
inline std::optional<Cycle> search(const CSR<Arc>& g) {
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
  int v= s, next= start[s], end= start[s + 1];  // いまの頂点と、まだ見ていない辺の範囲
  while(true) {
   if(next == end) {
    state[v]= State::done;
    if(st.empty()) break;
    v= st.back().v, next= st.back().next, end= start[v + 1], st.pop_back();
    continue;
   }
   const Arc a= dat[next++];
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
   v= a.to, next= start[v], end= start[v + 1];
  }
 }
 return std::nullopt;
}
// 無向の本体。n 頂点と、端点を構造化束縛で取り出せる辺の並び es。
template <class Es> std::optional<Cycle> peel(int n, const Es& es) {
 struct Node {
  int deg, nb;  // 残っている辺の数と、その相手の XOR
 };
 const int m= int(std::ranges::size(es));
 std::vector<Node> node(n, Node{0, 0});
 std::vector<int> q(n);
 for(int i= 0; i < m; ++i) {
  const auto& [a, b]= es[i];
  ++node[a].deg, node[a].nb^= int(b);
  ++node[b].deg, node[b].nb^= int(a);
 }
 int tail= 0;
 for(int v= 0; v < n; ++v)
  if(node[v].deg == 1) q[tail++]= v;
 // 待ち行列の先の頂点とその相手を先に読み、キャッシュミスを重ねる。待ち行列の頂点の nb は、相手か 0 のどちらか。
 for(int head= 0; head < tail; ++head) {
  if(head + 8 < tail) __builtin_prefetch(&node[q[head + 8]], 1);
  if(head + 4 < tail) __builtin_prefetch(&node[node[q[head + 4]].nb], 1);
  const int v= q[head];
  if(node[v].deg != 1) continue;  // 相手が先に削られて孤立した
  const int u= node[v].nb;
  node[v].deg= 0, --node[u].deg, node[u].nb^= v;
  if(node[u].deg == 1) q[tail++]= u;
 }
 int cur= 0;
 while(cur < n && node[cur].deg == 0) ++cur;
 if(cur == n) return std::nullopt;
 // 残った辺を頂点ごとに 2 本まで覚える (自己ループは 2 本とも同じ辺になる)。通った頂点は w0 を -1 にする。
 struct Slot {
  int e0, w0, e1, w1;
 };
 std::vector<Slot> slot(n, Slot{-1, -1, -1, -1});
 const auto add= [&](int v, int i, int w) {
  Slot& s= slot[v];
  if(s.e0 < 0) s.e0= i, s.w0= w;
  else if(s.e1 < 0) s.e1= i, s.w1= w;
 };
 for(int i= 0; i < m; ++i) {
  const auto& [a, b]= es[i];
  if(node[a].deg > 0 && node[b].deg > 0) add(int(a), i, int(b)), add(int(b), i, int(a));
 }
 Cycle c;
 int from= -1;
 while(slot[cur].w0 >= 0) {
  const Slot s= slot[cur];
  slot[cur].w0= -1;
  const bool second= s.e0 == from;
  from= second ? s.e1 : s.e0;
  c.vertex.push_back(cur), c.edge.push_back(from);
  cur= second ? s.w1 : s.w0;
 }
 // 歩いた道のうち、最後の頂点が前に通った所からが閉路。
 int k= int(c.vertex.size()) - 1;
 while(c.vertex[k] != cur) --k;
 c.vertex.erase(c.vertex.begin(), c.vertex.begin() + k), c.edge.erase(c.edge.begin(), c.edge.begin() + k);
 return c;
}
}  // namespace find_cycle_internal
template <EdgeRange Es> std::optional<Cycle> find_cycle_directed(int n, const Es& es) { return find_cycle_internal::search(adjacency_arc(n, es, Dir::forward)); }
template <EdgeRange Es> std::optional<Cycle> find_cycle_undirected(int n, const Es& es) { return find_cycle_internal::peel(n, es); }
