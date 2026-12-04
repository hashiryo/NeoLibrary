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
#include "neo/base/ds/graph/EdgeRange.hpp"
// s から t への短いほうから k 本の歩行 (walk。同じ頂点と辺を何度通ってもよい) の長さを、短い順に返す。歩行が k 本に
// 足りなければ、あるだけ返す。歩行が 1 本も無ければ空。
// 有向グラフ (頂点 n 個、辺の並び es、辺の番号で引く重み w) を受ける。辺 i は es[i] の [0] から [1] へ向かう。重みは 0 以上で、
// 返す長さが w の要素の型に収まること。長さの同じ歩行は別の歩行として数える。
//
// Eppstein の方法。
// 1. t から逆向きに Dijkstra して d[v] = dist(v, t) を出す。d[s] が無限なら歩行は無い。
// 2. t へ向かう最短路の木を作る。v の木の辺は、d[v] = 重み + d[行き先] を満たす Dijkstra が緩めた辺 1 本。
// 3. 木の辺でない辺 e = (u -> v) を「横道」と呼び、δ(e) = 重み + d[v] - d[u] >= 0 を持たせる。
// 4. 各頂点 v について、v から t への木の道の上の横道を集めた永続のヒープ H(v) を作る。
//    H(v) = meld(v から出る横道, H(木の子)) を木の順 (t から外へ) に。
//    節は横道の辺の番号を持ち、行き先が v のヒープは、辺を取ったあとに H(行き先) の続きとして表す。
// 5. 列挙: 最初の答えは d[s]。優先度付きキューに (d[s] + δ(H(s) の根), 根) を入れる。取り出した (cost, h) を答えに足し、
//    h の左の子・右の子 (同じ位置の別の横道) と、続きの H(横道の行き先) の根を、差の分だけ cost を直して push する。
// ヒープは経路複写の永続左ist ヒープをヘッダの中で持つ (melding で節を書き換えない)。O((n + m) log n + k log k)。
namespace k_shortest_walks_internal {
// 経路複写の永続左ist ヒープ。節は配列に積み、番号で持つ。0 は空。melding は、根から下りながら節を写す。
template <class W> class PersistentHeap {
public:
 [[gnu::always_inline]] PersistentHeap(): node_(1, Node{W(0), 0, 0, 0, -1}) {}
 [[gnu::always_inline]] static int empty() { return 0; }
 void reserve(std::size_t n) { node_.reserve(n); }
 // 辺 e の横道を 1 つだけ持つヒープを作る。
 [[gnu::always_inline]] int make(W key, int e) {
  node_.push_back(Node{key, 0, 0, 1, e});
  return (int)node_.size() - 1;
 }
 // a と b を併合した新しい根を返す。a と b は書き換えない。
 int meld(int a, int b) {
  if(a == 0) return b;
  if(b == 0) return a;
  if(node_[b].key < node_[a].key) std::swap(a, b);
  Node nd= node_[a];  // 写してから子を差し替える (経路複写)
  nd.r= meld(nd.r, b);
  const int rl= nd.l ? node_[nd.l].rank : 0, rr= nd.r ? node_[nd.r].rank : 0;
  if(rl < rr) std::swap(nd.l, nd.r);
  nd.rank= (nd.r ? node_[nd.r].rank : 0) + 1;
  node_.push_back(nd);
  return (int)node_.size() - 1;
 }
 [[gnu::always_inline]] const W& key(int h) const { return node_[h].key; }
 [[gnu::always_inline]] int left(int h) const { return node_[h].l; }
 [[gnu::always_inline]] int right(int h) const { return node_[h].r; }
 [[gnu::always_inline]] int edge(int h) const { return node_[h].e; }
 struct Node {
  W key;
  int l, r, rank, e;
 };
private:
 std::vector<Node> node_;
};
}  // namespace k_shortest_walks_internal
template <EdgeRange Es, class Ws>
std::vector<std::ranges::range_value_t<Ws>> k_shortest_walks(int n, int s, int t, int k, const Es& es, const Ws& w) {
 using W= std::ranges::range_value_t<Ws>;
 namespace internal= k_shortest_walks_internal;
 assert(es.size() == w.size());
 assert(0 <= s && s < n && 0 <= t && t < n);
 const int m= (int)es.size();
 for(int i= 0; i < m; ++i) {
  const auto& [a, b]= es[i];
  assert(0 <= a && a < n && 0 <= b && b < n);
 }
 if(k <= 0) return {};
 const W INF= std::numeric_limits<W>::max() / 4;
 // 逆向きの Dijkstra。辺 e を、行き先 eb[e] の側から集めた CSR で持つ。
 std::vector<int> off(n + 1, 0), ea(m), eb(m), from(m);
 for(int e= 0; e < m; ++e) {
  const auto& [a, b]= es[e];
  ea[e]= a, eb[e]= b, ++off[b + 1];
 }
 for(int v= 0; v < n; ++v) off[v + 1]+= off[v];
 {
  std::vector<int> it(off.begin(), off.end() - 1);
  for(int e= 0; e < m; ++e) from[it[eb[e]]++]= e;
 }
 std::vector<W> d(n, INF);
 std::vector<int> te(n, -1);  // v の木の辺 (v から t へ向かう)
 {
  using P= std::pair<W, int>;
  std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
  d[t]= W(0), pq.emplace(W(0), t);
  while(!pq.empty()) {
   const auto [dv, v]= pq.top();
   pq.pop();
   if(dv != d[v]) continue;
   for(int i= off[v]; i < off[v + 1]; ++i) {
    const int e= from[i];
    const W nd= dv + w[e];
    if(nd < d[ea[e]]) d[ea[e]]= nd, te[ea[e]]= e, pq.emplace(nd, ea[e]);
   }
  }
 }
 if(d[s] == INF) return {};
 // 木の順 (t から外へ)。
 std::vector<int> thead(n, -1), tnxt(n), tchild(n);
 for(int v= 0; v < n; ++v)
  if(v != t && te[v] != -1) tchild[v]= eb[te[v]], tnxt[v]= thead[tchild[v]], thead[tchild[v]]= v;
 std::vector<int> order;
 order.reserve(n), order.push_back(t);
 for(size_t i= 0; i < order.size(); ++i)
  for(int c= thead[order[i]]; c != -1; c= tnxt[c]) order.push_back(c);
 // 頂点ごとの、そこから出る横道の辺。
 std::vector<int> ehead(n, -1), enxt(m);
 for(int e= 0; e < m; ++e) {
  if(te[ea[e]] == e) continue;
  if(d[ea[e]] == INF || d[eb[e]] == INF) continue;
  enxt[e]= ehead[ea[e]], ehead[ea[e]]= e;
 }
 // H(v) を木の順に作る。
 internal::PersistentHeap<W> heap;
 // 節は、横道 1 本につき 1 つと、meld が写す分だけ増える。いちばん多い dense の入力では辺の数の 8.9 倍に
 // なった。予約が足りないと倍々に伸び、そのたびに全部を写して遅くなるので、余裕を見て 20 倍を予約する。
 heap.reserve((size_t)m * 20 + 16);
 std::vector<int> root(n, 0), tracks;
 for(const int v: order) {
  int cur= (v == t) ? 0 : root[tchild[v]];
  tracks.clear();
  for(int e= ehead[v]; e != -1; e= enxt[e]) tracks.push_back(e);
  std::sort(tracks.begin(), tracks.end(), [&](int x, int y) { return w[x] + d[eb[x]] - d[ea[x]] < w[y] + d[eb[y]] - d[ea[y]]; });
  for(const int e: tracks) cur= heap.meld(cur, heap.make(w[e] + d[eb[e]] - d[ea[e]], e));
  root[v]= cur;
 }
 std::vector<W> ans;
 ans.reserve(k), ans.push_back(d[s]);
 using Q= std::pair<W, int>;
 std::priority_queue<Q, std::vector<Q>, std::greater<Q>> pq;
 if(root[s]) pq.emplace(d[s] + heap.key(root[s]), root[s]);
 while((int)ans.size() < k) {
  if(pq.empty()) break;
  const auto [cost, h]= pq.top();
  pq.pop();
  ans.push_back(cost);
  const W dh= heap.key(h);
  if(const int l= heap.left(h)) pq.emplace(cost - dh + heap.key(l), l);
  if(const int r= heap.right(h)) pq.emplace(cost - dh + heap.key(r), r);
  if(const int cont= root[eb[heap.edge(h)]]) pq.emplace(cost + heap.key(cont), cont);
 }
 return ans;
}
