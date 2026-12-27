#pragma once
// 森の辺を切り貼りしながら、連結成分の積と、辺 (v, p) について p を親とした v の部分木の積を答える (Euler Tour Tree)。
// 木を、頂点の節と辺ごとの 2 つの向きの節を並べた巡回列にして、splay 木で持つ。部分木は p->v の節から v->p の節までで、その
// 区間に作用を遅延で当てる。辺を張るときは、根を付け替えずに、u の列の u の直後へ v の列を割り込ませる (splay 3 回)。
// 頂点の数は、回転では差で直す。2 段の回転はまとめて行う。
// M はモノイド (using T、static T ti()、static T op(T, T)) で、作用 (using E、mp(T&, E) か mp(T&, E, int)、cp(E&, E)) が
// あれば部分木への作用も使える。mp の int は頂点の数で、0 のときは値を変えないこと。操作は償却 O(log N)。
// 記録は algo-notes の notes/dynamic-tree.md。
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/util/alloc.hpp"

namespace euler_tour_tree_internal {
// 2 の冪の大きさの開番地法の表。V は trivially copyable で、値 0 が空の印になること。
// 埋まりが半分を超えたら広げ、消した跡は墓標にして広げ直すときに落とす。キーに 0 は使えない。
template <class V>
class OpenTable {
 struct Slot {
  unsigned long long k;
  V v;
 };
 std::vector<Slot> t;
 std::size_t mask, shift, live, used;
 static constexpr unsigned long long TOMB = ~0ull;
 std::size_t home(unsigned long long k) const { return std::size_t((k * 0x9E3779B97F4A7C15ull) >> shift); }
 void put(unsigned long long k, const V& v) {
  std::size_t h = home(k);
  while (t[h].k && t[h].k != TOMB) h = (h + 1) & mask;
  if (!t[h].k) ++used;
  t[h].k = k, t[h].v = v, ++live;
 }
 void rehash(std::size_t cap, std::size_t new_shift) {
  std::vector<Slot> old;
  old.swap(t);
  t.assign(cap, Slot{});
  mask = cap - 1, shift = new_shift, live = 0, used = 0;
  for (const Slot& s : old)
   if (s.k && s.k != TOMB) put(s.k, s.v);
 }

 public:
 OpenTable(): t(16), mask(15), shift(60), live(0), used(0) {}
 void insert(unsigned long long k, const V& v) {
  if ((used + 1) * 2 > mask + 1) {
   if ((live + 1) * 2 <= mask + 1) rehash(mask + 1, shift);
   else rehash((mask + 1) * 2, shift - 1);
  }
  put(k, v);
 }
 // 無ければ nullptr。
 const V* find(unsigned long long k) const {
  std::size_t h = home(k);
  while (t[h].k) {
   if (t[h].k == k) return &t[h].v;
   h = (h + 1) & mask;
  }
  return nullptr;
 }
 bool contains(unsigned long long k) const { return find(k) != nullptr; }
 void erase(unsigned long long k) {
  std::size_t h = home(k);
  while (t[h].k != k) h = (h + 1) & mask;
  t[h].k = TOMB, --live;
 }
};
// 1 MB 以上の確保は 2 MB 境界に寄せ、Linux では huge page を頼む。
template <class T>
using Vec = std::vector<T, alloc_internal::AllocNoInit<T>>;
template <class M, bool AC= Action<M>> struct Lazy {};
template <class M> struct Lazy<M, true> {
 typename M::E laz{};
};
template <class M> struct Node {
 typename M::T val= M::ti(), sum= M::ti();
 [[no_unique_address]] Lazy<M> ex;
 int ch[2]= {0, 0}, par= 0;
 int cnt= 0;        // 部分木の頂点の節の数
 bool lazf= false;  // 遅延が残っているか
};
}  // namespace euler_tour_tree_internal

template <class M> class EulerTourTree {
 public:
 // a は u->v の向きの節、b は v->u の向きの節。
 struct Edge {
  int u, v, a, b;
 };

 private:
 using T= typename M::T;
 using E= typename ActionOf<M>::type;
 using Node= euler_tour_tree_internal::Node<M>;
 static constexpr bool AC= Action<M>;
 static_assert(!ActionMayFail<M>, "EulerTourTree does not take an action whose mp returns bool (Segment Tree Beats)");
 int n;
 euler_tour_tree_internal::Vec<Node> t;  // 頂点の節は 1 .. n、そのあとに辺の節
 std::vector<int> free_nodes;
 euler_tour_tree_internal::OpenTable<Edge> es;
 static unsigned long long key(int u, int v) {
  if(u > v) std::swap(u, v);
  return (unsigned long long)(unsigned)u << 32 | (unsigned)v;
 }
 [[gnu::always_inline]] void pull(int x) {
  Node& a= t[x];
  a.sum= M::op(M::op(t[a.ch[0]].sum, a.val), t[a.ch[1]].sum);
 }
 [[gnu::always_inline]] void put(int x, const E& e) {
  if constexpr(AC) {
   if(!x) return;
   Node& a= t[x];
   if(x <= n) apply_action<M>(a.val, e, 1);
   apply_action_nonempty<M>(a.sum, e, a.cnt);
   if(a.lazf) M::cp(a.ex.laz, e);
   else a.ex.laz= e, a.lazf= true;
  }
 }
 [[gnu::always_inline]] void push(int x) {
  if constexpr(AC)
   if(t[x].lazf) put(t[x].ch[0], t[x].ex.laz), put(t[x].ch[1], t[x].ex.laz), t[x].lazf= false;
 }
 // x を、木の根か、祖先 top のすぐ下まで上げる。
 void splay(int x, int top= 0) {
  push(x);
  int p= t[x].par;
  if(p == top) return;
  int c= t[x].cnt;
  for(int g; p != top; p= g) {
   g= t[p].par;
   if constexpr(AC) {
    if(g != top) push(g);
    push(p), push(x);
   }
   const int cp= t[p].cnt, d= t[p].ch[1] == x;
   if(g == top) {
    const int b= t[x].ch[!d];
    t[p].ch[d]= b, t[b].par= p, t[p].par= x, t[x].ch[!d]= p, t[p].cnt= cp - c + t[b].cnt, c= cp, pull(p);
    if(g) t[g].ch[t[g].ch[1] == p]= x;
    p= g;
    break;
   }
   const int cg= t[g].cnt, e= t[g].ch[1] == p, up= t[g].par, b= t[x].ch[!d];
   t[p].ch[d]= b, t[b].par= p, t[p].par= x, t[x].ch[!d]= p;
   if(d == e) {
    const int a= t[p].ch[!d];
    t[g].ch[d]= a, t[a].par= g, t[p].ch[!d]= g, t[g].par= p;
    t[g].cnt= cg - cp + t[a].cnt, t[p].cnt= cg - c + t[b].cnt, pull(g), pull(p);
   } else {
    const int a= t[x].ch[d];
    t[g].ch[e]= a, t[a].par= g, t[x].ch[d]= g, t[g].par= x;
    t[p].cnt= cp - c + t[b].cnt, t[g].cnt= cg - cp + t[a].cnt, pull(p), pull(g);
   }
   c= cg;
   if(up) t[up].ch[t[up].ch[1] == g]= x;
   g= up;
  }
  t[x].par= p, t[x].cnt= c, pull(x);
 }
 // 根 x の子 d を切り離して返す。
 int detach(int x, int d) {
  const int c= t[x].ch[d];
  if(c) t[x].ch[d]= 0, t[c].par= 0, t[x].cnt-= t[c].cnt;
  return c;
 }
 void attach(int x, int d, int c) {
  if(c) t[x].ch[d]= c, t[c].par= x, t[x].cnt+= t[c].cnt;
 }
 // 木 l の列の後ろに木 r の列をつなぎ、根を返す。
 int merge(int l, int r) {
  if(!l || !r) return l ? l : r;
  while(t[l].ch[1]) l= t[l].ch[1];
  return splay(l), attach(l, 1, r), pull(l), l;
 }
 // p->v の節 s と v->p の節 t を、根とそのすぐ下に出す。v の側は、t が右の子なら t の左、左の子なら s の右と t の左。
 std::pair<int, int> expose(int v, int p) {
  const Edge* e= es.find(key(v, p));
  assert(e);
  const int s= e->u == v ? e->b : e->a, q= e->u == v ? e->a : e->b;
  return splay(s), splay(q, s), std::pair(s, q);
 }
 int arc() {
  if(free_nodes.empty()) return t.emplace_back(), int(t.size()) - 1;
  const int x= free_nodes.back();
  return free_nodes.pop_back(), t[x]= Node(), x;
 }
 // seq の [l, r) から、区間の中央を根にした釣り合った木を組む。根を返す。
 int build_balanced(const std::vector<int>& seq, int l, int r) {
  if(l >= r) return 0;
  const int m= (l + r) >> 1, x= seq[m];
  t[x].ch[0]= t[x].ch[1]= t[x].par= 0;
  attach(x, 0, build_balanced(seq, l, m)), attach(x, 1, build_balanced(seq, m + 1, r));
  return pull(x), x;
 }

 public:
 explicit EulerTourTree(int n_): n(n_), t(std::size_t(n_) + 1) {
  t.reserve(3 * std::size_t(n) + 8);  // 森なら辺の節は 2(n - 1) 個まで
  for(int v= 1; v <= n; ++v) t[v].cnt= 1;
 }
 // 辺の列 (森でもよい) と頂点の値から O(N) で組む。
 template <EdgeRange Es> EulerTourTree(int n_, const Es& edges, const std::vector<T>& a): EulerTourTree(n_) {
  const int m= int(edges.size()), base= n + 1;
  t.resize(std::size_t(n) + 1 + 2 * std::size_t(m));
  for(int v= 0; v < n; ++v) t[v + 1].val= t[v + 1].sum= a[v];
  // 頂点ごとの辺の列。2 e + d は、辺 e の端 d から出る向き。
  std::vector<int> head(n + 1), adj(2 * std::size_t(m));
  for(const auto& [u, v]: edges) ++head[u], ++head[v];
  for(int i= 0, s= 0; i <= n; ++i) s+= head[i], head[i]= s;
  std::vector<std::array<int, 2>> ends(m);
  for(int e= m; e--;) {
   const auto& [u0, v0]= edges[e];
   const int u= u0, v= v0;
   ends[e]= {u, v}, adj[--head[v]]= 2 * e + 1, adj[--head[u]]= 2 * e, es.insert(key(u, v), Edge{u, v, base + 2 * e, base + 2 * e + 1});
  }
  std::vector<int> it(head.begin(), head.end() - 1), in(n, -2), seq;
  for(int r= 0; r < n; ++r) {
   if(in[r] != -2) continue;
   seq.assign(1, r + 1), in[r]= -1;
   for(int u= r;;) {
    if(it[u] == head[u + 1]) {
     const int e= in[u];  // u へ入った向き
     if(e < 0) break;
     seq.push_back(base + (e ^ 1)), u= ends[e >> 1][e & 1];
     continue;
    }
    const int e= adj[it[u]++];
    if(e == (in[u] ^ 1) && in[u] >= 0) continue;
    const int v= ends[e >> 1][~e & 1];
    assert(in[v] == -2);  // 入力は森 (閉路も重複辺も無い)
    in[v]= e, seq.push_back(base + e), seq.push_back(v + 1), u= v;
   }
   build_balanced(seq, 0, int(seq.size()));
  }
 }
 int size() const { return n; }
 bool edge_exists(int u, int v) const { return es.contains(key(u, v)); }
 T get(int v) { return splay(v + 1), t[v + 1].val; }
 void set(int v, T x) { splay(v + 1), t[v + 1].val= std::move(x), pull(v + 1); }
 // 辺 (u, v) を張る。u の列 A u B と v の列 C v D を、A u a v D C b B にする。
 void link(int u, int v) {
  const int a= arc(), b= arc();
  es.insert(key(u, v), Edge{u, v, a, b});
  const int x= u + 1, y= v + 1;
  splay(x), splay(y);
  assert(x != y && !t[x].par);  // 同じ成分の 2 頂点をつなぐと巡回列が二重になる
  const int B= detach(x, 1), C= detach(y, 0), D= detach(y, 1);
  attach(b, 0, C), attach(b, 1, B), pull(b);
  attach(y, 0, a), attach(y, 1, merge(D, b)), pull(y);
  attach(x, 1, y), pull(x);
 }
 void cut(int u, int v) {
  const Edge* f= es.find(key(u, v));
  assert(f);
  const int a= f->a, b= f->b;
  es.erase(key(u, v));
  splay(a);
  const int P= detach(a, 0), S= detach(a, 1);  // 列は P a S
  splay(b);
  const bool first= P && (P == b || t[P].par);  // b は P の中にあったか
  const int L= detach(b, 0), R= detach(b, 1);
  first ? merge(L, S) : merge(P, R);
  free_nodes.push_back(a), free_nodes.push_back(b);
 }
 bool connected(int u, int v) { return splay(u + 1), u == v || (splay(v + 1), t[u + 1].par); }
 // 頂点 v の木の全体の積。
 T prod_tree(int v) { return splay(v + 1), t[v + 1].sum; }
 // 木の全体の頂点の数。
 int tree_size(int v) { return splay(v + 1), t[v + 1].cnt; }
 // 木の全体への作用。
 void apply_tree(int v, const E& e) {
  static_assert(AC, "\"apply_tree\" is not available");
  splay(v + 1), put(v + 1, e);
 }
 // 辺 (v, p) について、p を親とした v の部分木の積。v と p は辺で結ばれていること。
 T prod_subtree(int v, int p) {
  const auto [s, q]= expose(v, p);
  const T& x= t[t[q].ch[0]].sum;
  return t[s].ch[1] == q ? x : M::op(t[t[s].ch[1]].sum, x);
 }
 // 辺 (v, p) について、p を親とした v の部分木への作用。
 void apply_subtree(int v, int p, const E& e) {
  static_assert(AC, "\"apply_subtree\" is not available");
  const auto [s, q]= expose(v, p);
  if(t[s].ch[1] != q) put(t[s].ch[1], e);
  put(t[q].ch[0], e), pull(q), pull(s);
 }
};
