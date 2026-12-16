#pragma once
// オンラインの動的連結性 (Holm–de Lichtenberg–Thorup の段つき ETT)。辺の追加と削除、連結性、連結成分の積を
// O(log^2 N) 償却で答える。段ごとに Euler Tour Tree を持ち、森の辺と非木辺を段に振り分ける。段の ETT は
// 64 bit の flag に辺の両端、部分木の頂点数、高い段の辺と非木辺の印を詰める。今の Library の
// OnlineDynamicConnectivity と EulerTourTree の核を写した (記録は algo-notes の notes/dynamic-tree.md)。
// 単純グラフが前提で、同じ 2 頂点の組の生きた辺は 1 本まで、自己ループは渡さないこと (入力で保証されて
// いる問題にだけ使う)。link(x, x) は連結性に効かない非木辺として入り、2 回目からは捨てられ、cut(x, x)
// の 1 回で消える。同じ組をもう一度 link したときは、木の辺がある組では非木辺が 1 本加わり、非木辺の
// 控えがある組では捨てられる。cut(x, y) は非木辺の控えから先に消し、控えが無ければ木の辺を消して
// 代わりの辺を探す。無い組の cut(x, y) は何もしない。
// 木の辺を切ったとき、先に段 0 の森で一方の側の非木辺の乱数の xor を引く。生きている非木辺の両端の
// 頂点に辺ごとの乱数の値を xor で置いておき、成分ごとの xor を段 0 の ETT に持たせると、xor は切った所を
// 渡る非木辺の乱数の xor だけになる。0 なら渡る非木辺が無いので、段の探索と段の上げを省いて成分を
// 分けるだけでよい (木が 2 つに分かれても HLT の不変条件は保たれる)。0 でなければ今までどおり Replace を
// 走らせる。乱数の種は作るたびに時計と this から引き直す。省いた判定が誤るのは、渡る非木辺があるのに
// xor が偶然 0 になる向きだけで、木の辺の cut 1 回あたり 2^-64 ほど (成分を分けすぎる誤り)。このため
// 正しさは確率つきになるが、償却 O(log^2 N) の時間の保証は変わらない。
// 記憶は、段の ETT の節に部分木の xor を 8 byte 足した分 (NODE_SIZE= 4*10^6 で 32 MB) と、頂点ごとの
// 乱数の配列 (頂点あたり 8 byte) が増える。
// M はモノイド (T、ti、op) か作用 (T、E、mp、cp) を持つ。M= void のときは連結性と辺の切り貼りだけ。
// 段の ETT は型ごとに 1 つの置き場を共有するので、同時に 2 つ以上の OnlineDynamicConnectivity を作らないこと。
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"

namespace online_dynamic_connectivity_internal {
// 2 の冪の大きさの開番地法の表。キーに 0 は使えない。埋まりが半分を超えたら広げ、
// 消した跡は墓標にして広げ直すときに落とす。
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
// 段ごとの非木辺の集合。1 本の辺を両端の頂点の双方向リストに 1 つずつ置き、頂点ごとの本数を持つ。
// replace が頂点ごとに反復するので、開番地法の表ではなく、リストと本数で持つ。
class LevelEdges {
 struct Ent {
  int to, nxt, prv;
 };
 std::vector<int> deg, head;
 std::vector<Ent> pool;
 std::vector<int> free_ent;
 int alloc_ent(int to, int nxt) {
  if (!free_ent.empty()) {
   const int i = free_ent.back();
   free_ent.pop_back();
   return pool[i] = Ent{to, nxt, -1}, i;
  }
  const int i = int(pool.size());
  pool.push_back(Ent{to, nxt, -1});
  return i;
 }
 void free_ent_(int i) { free_ent.push_back(i); }
 // s のリストから to == d の要素を外す。無ければ -1。
 int unlink(int s, int d) {
  for (int i = head[s]; i != -1; i = pool[i].nxt)
   if (pool[i].to == d) {
    if (pool[i].prv != -1) pool[pool[i].prv].nxt = pool[i].nxt;
    else head[s] = pool[i].nxt;
    if (pool[i].nxt != -1) pool[pool[i].nxt].prv = pool[i].prv;
    return i;
   }
  return -1;
 }

 public:
 explicit LevelEdges(int n): deg(n, 0), head(n, -1) {}
 int count(int s) const { return deg[s]; }
 bool has(int s, int d) const {
  for (int i = head[s]; i != -1; i = pool[i].nxt)
   if (pool[i].to == d) return true;
  return false;
 }
 // 辺 (s, d) を両端のリストに入れる。すでにあれば何もしない。入れたら真を返す。
 bool insert(int s, int d) {
  if (has(s, d)) return false;
  const int es = alloc_ent(d, head[s]);
  if (head[s] != -1) pool[head[s]].prv = es;
  head[s] = es;
  const int ed = alloc_ent(s, head[d]);
  if (head[d] != -1) pool[head[d]].prv = ed;
  head[d] = ed;
  ++deg[s], ++deg[d];
  return true;
 }
 // 辺 (s, d) を両端のリストから外す。
 void erase(int s, int d) {
  const int es = unlink(s, d), ed = unlink(d, s);
  assert(es != -1 && ed != -1);
  free_ent_(es), free_ent_(ed);
  --deg[s], --deg[d];
 }
 // s に接する辺を 1 本 (s, d) として取り出す。無ければ偽。
 bool pop(int s, int& d) {
  if (head[s] == -1) return false;
  d = pool[head[s]].to;
  erase(s, d);
  return true;
 }
};
template <class M, bool = Monoid<M> || Action<M>>
struct ValueOf {
 using type = std::nullptr_t;
};
template <class M>
struct ValueOf<M, true> {
 using type = typename M::T;
};
template <class M, bool = Action<M>>
struct EOf {
 using type = std::nullptr_t;
};
template <class M>
struct EOf<M, true> {
 using type = typename M::E;
};

template <class M, std::size_t NODE_SIZE>
class EulerTourTree {
 using node_id = int;
 using vertex_id = int;
 static constexpr bool mono = Monoid<M>;
 static constexpr bool dual = Action<M>;
 struct NodeBase {
  node_id ch[2] = {0, 0};
  node_id par = 0;
  std::uint64_t flag = 0;
  std::uint64_t xs = 0;  // 部分木の頂点の値 (生きている非木辺の乱数の xor) の xor
 };
 template <class, bool MO, bool DU>
 struct NodeType: NodeBase {};
 template <class D>
 struct NodeType<D, true, false>: NodeBase {
  typename M::T val= M::ti(), sum= M::ti();
 };
 template <class D>
 struct NodeType<D, false, true>: NodeBase {
  typename M::E laz{};
  bool lazf= false;
 };
 template <class D>
 struct NodeType<D, true, true>: NodeBase {
  typename M::T val= M::ti(), sum= M::ti();
  typename M::E laz{};
  bool lazf= false;
 };
 using Node = NodeType<void, mono, dual>;
 static inline Node* nd = new Node[NODE_SIZE];
 static inline node_id ni = 1;
 // 頂点ごとの値 (生きている非木辺の乱数の xor)。OnlineDynamicConnectivity が頂点の数だけ持ち、
 // 段の ETT 全部で共有する。集約は段の 0 の森でだけ引くので、ほかの段の xs は古くなってよい。
 static inline std::uint64_t* xval = nullptr;
 node_id n_st;
 [[gnu::always_inline]] static void update(node_id i) {
  nd[i].flag &= 0xffffffffff00000f;
  const bool vertex = (nd[i].flag >> 44) == ((nd[i].flag >> 24) & 0xfffff);
  nd[i].flag |= std::uint64_t(vertex) << 4;
  nd[i].flag &= -11ll, nd[i].flag |= (nd[i].flag << 1) & 0b1111;
  std::uint64_t xs = vertex ? xval[nd[i].flag >> 44] : 0;
  if constexpr (mono) nd[i].sum= nd[i].val;
  if (nd[i].ch[0]) {
   nd[i].flag+= (nd[nd[i].ch[0]].flag & 0xfffff0), nd[i].flag|= nd[nd[i].ch[0]].flag & 0b1010;
   xs ^= nd[nd[i].ch[0]].xs;
   if constexpr (mono) nd[i].sum= M::op(nd[nd[i].ch[0]].sum, nd[i].sum);
  }
  if (nd[i].ch[1]) {
   nd[i].flag+= (nd[nd[i].ch[1]].flag & 0xfffff0), nd[i].flag|= nd[nd[i].ch[1]].flag & 0b1010;
   xs ^= nd[nd[i].ch[1]].xs;
   if constexpr (mono) nd[i].sum= M::op(nd[i].sum, nd[nd[i].ch[1]].sum);
  }
  nd[i].xs= xs;
 }
 template <class T, class E>
 static void map(T& v, E x, int sz) {
  apply_action<M>(v, x, sz);
 }
 static void propagate(node_id i, const typename EOf<M>::type& x) {
  if constexpr (dual) {
   if (nd[i].lazf) M::cp(nd[i].laz, x);
   else nd[i].laz= x, nd[i].lazf= true;
   if ((nd[i].flag >> 44) == ((nd[i].flag >> 24) & 0xfffff)) map(nd[i].val, x, 1);
   if constexpr (mono) map(nd[i].sum, x, int((nd[i].flag >> 4) & 0xfffff));
  }
 }
 static void push(node_id i) {
  if constexpr (dual) {
   if (!nd[i].lazf) return;
   if (nd[i].ch[0]) propagate(nd[i].ch[0], nd[i].laz);
   if (nd[i].ch[1]) propagate(nd[i].ch[1], nd[i].laz);
   nd[i].lazf= false;
  }
 }
 [[gnu::always_inline]] static int dir(node_id i) { return nd[nd[i].par].ch[1] == i; }
 [[gnu::always_inline]] static void rot(node_id i) {
  node_id p= nd[i].par;
  const int d= dir(i);
  if ((nd[p].ch[d]= nd[i].ch[!d])) nd[nd[p].ch[d]].par= p;
  nd[i].ch[!d]= p;
  if ((nd[i].par= nd[p].par)) nd[nd[p].par].ch[dir(p)]= i;
  nd[p].par= i, update(p);
 }
 static void splay(node_id i) {
  if constexpr (dual) push(i);
  for (node_id p= nd[i].par; p; rot(i), p= nd[i].par) {
   node_id pp= nd[p].par;
   if constexpr (dual) {
    if (pp) push(pp);
    push(p), push(i);
   }
   if (pp) rot(dir(i) == dir(p) ? p : i);
  }
  update(i);
 }
 [[gnu::always_inline]] static node_id merge_back(node_id l, node_id r) {
  if (!l) return r;
  if (!r) return l;
  while (nd[l].ch[1]) l= nd[l].ch[1];
  return splay(l), nd[nd[r].par= l].ch[1]= r, update(l), l;
 }
 [[gnu::always_inline]] static std::pair<node_id, node_id> split(node_id i) {
  splay(i);
  const node_id l= nd[i].ch[0];
  return nd[i].ch[0]= nd[l].par= 0, update(i), std::make_pair(l, i);
 }
 [[gnu::always_inline]] static void reroot(node_id v) {
  auto p= split(v);
  merge_back(p.second, p.first), splay(v);
 }
 [[gnu::always_inline]] static bool same_root(node_id i, node_id j) {
  if (i) splay(i);
  if (j) splay(j);
  while (nd[i].par) i= nd[i].par;
  while (nd[j].par) j= nd[j].par;
  return i == j;
 }
 [[gnu::always_inline]] node_id new_edge(int s, int d, bool hi) {
  const int i= ni++, ri= ni++;
  nd[i].flag= (std::uint64_t(s) << 44) | (std::uint64_t(d) << 24) | hi;
  nd[ri].flag= (std::uint64_t(d) << 44) | (std::uint64_t(s) << 24);
  return i;
 }
 OpenTable<node_id> emp;  // 辺の両端 -> その辺の向きの節

 public:
 using T= typename ValueOf<M>::type;
 using E= typename EOf<M>::type;
 EulerTourTree()= default;
 explicit EulerTourTree(int N): n_st(ni) {
  ni+= N;
  for (int i= 0; i < N; ++i) nd[i + n_st].flag= 0x100001000000 * (std::uint64_t)i;
 }
 const T& operator[](vertex_id x) { return get(x); }
 const T& get(vertex_id x) {
  static_assert(mono || dual, "\"get\" is not available");
  return nd[x + n_st].val;
 }
 void set(vertex_id x, T val) {
  static_assert(mono || dual, "\"set\" is not available");
  splay(x+= n_st), nd[x].val= val, update(x);
 }
 bool edge_exist(vertex_id x, vertex_id y) {
  if (x > y) std::swap(x, y);
  return emp.contains((unsigned long long)(unsigned)x << 32 | (unsigned)y);
 }
 void link(vertex_id x, vertex_id y, bool hi= true) {
  if (x > y) std::swap(x, y);
  const int ei= new_edge(x, y, hi);
  emp.insert((unsigned long long)(unsigned)x << 32 | (unsigned)y, ei);
  x+= n_st, y+= n_st, reroot(x), reroot(y);
  nd[nd[x].par= ei].ch[0]= x, nd[nd[y].par= ei].ch[1]= y;
  update(ei), merge_back(ei, ei + 1);
 }
 void cut(vertex_id x, vertex_id y) {
  if (x > y) std::swap(x, y);
  int ei= *emp.find((unsigned long long)(unsigned)x << 32 | (unsigned)y); const int rei= ei + 1;
  emp.erase((unsigned long long)(unsigned)x << 32 | (unsigned)y);
  auto [pl, pr]= split(ei);
  node_id left, center, right;
  if (pl && same_root(pl, rei)) {
   auto [ql, qr]= split(rei);
   left= ql, center= nd[qr].ch[1], right= nd[pr].ch[1], nd[center].par= 0;
  } else {
   splay(ei), nd[ei= nd[ei].ch[1]].par= 0;
   auto [ql, qr]= split(rei);
   splay(pl), left= pl, right= nd[qr].ch[1];
  }
  nd[right].par= 0, merge_back(left, right);
 }
 bool connected(vertex_id x, vertex_id y) { return same_root(x + n_st, y + n_st); }
 void subedge_set(vertex_id x, bool val) {
  const std::uint64_t one= 1;
  splay(x+= n_st);
  if (val) nd[x].flag|= one << 2;
  else nd[x].flag&= -(one << 2) - 1;
  update(x);
 }
 std::size_t tree_size(vertex_id x) { return splay(x+= n_st), ((nd[x].flag >> 4) & 0xfffff); }
 // 頂点ごとの値の配列を渡す。作る側が 1 回だけ呼ぶ。
 static void attach_vertex_values(std::uint64_t* v) { xval= v; }
 // 頂点 x の値に v を xor し、非木辺の印を mark にする (mark が -1 なら印は変えない)。
 // splay 1 回で両方を済ませるので、印を付ける所からは subedge_set を呼ばない。
 void xor_vertex(vertex_id x, std::uint64_t v, int mark= -1) {
  splay(x+= n_st), xval[x - n_st]^= v;
  if (mark == 0) nd[x].flag&= -(std::uint64_t(1) << 2) - 1;
  else if (mark > 0) nd[x].flag|= std::uint64_t(1) << 2;
  update(x);
 }
 // x の木 (成分) の頂点の値の xor。
 std::uint64_t xor_tree(vertex_id x) { return splay(x+= n_st), nd[x].xs; }
 T prod_tree(vertex_id x) {
  static_assert(mono, "\"prod\" is not available");
  return splay(x+= n_st), nd[x].sum;
 }
 T prod_subtree(vertex_id x, vertex_id par= -1) {
  static_assert(mono, "\"prod\" is not available");
  if (par == -1) return prod_tree(x);
  cut(x, par);
  const T ret= prod_tree(x);
  link(x, par);
  return ret;
 }
 void apply_tree(vertex_id x, E v) {
  static_assert(dual, "\"apply\" is not available");
  splay(x+= n_st), propagate(x, v), push(x);
 }
 void apply_subtree(vertex_id x, vertex_id par, E v) {
  static_assert(dual, "\"apply\" is not available");
  cut(x, par), apply_tree(x, v), link(x, par);
 }
 template <class Func>
 void hilevel_edges(vertex_id v, Func f) {
  splay(v+= n_st);
  while (v && (nd[v].flag & 0b0010))
   while (1) {
    if (nd[v].flag & 0b0001) {
     f((nd[v].flag >> 44), ((nd[v].flag >> 24) & 0xfffff)), splay(v), nd[v].flag&= -2ll, update(v);
     break;
    } else v= nd[v].ch[!(nd[v].ch[0] && (nd[nd[v].ch[0]].flag & 0b0010))];
   }
 }
 template <class Func>
 int subedges(vertex_id v, Func f) {
  splay(v+= n_st);
  while (v && (nd[v].flag & 0b1000))
   for (bool loop= true; loop;) {
    if (nd[v].flag & 0b0100) {
     if (f(vertex_id(nd[v].flag >> 44))) return 1;
     splay(v), loop= false;
    } else v= nd[v].ch[!(nd[v].ch[0] && (nd[nd[v].ch[0]].flag & 0b1000))];
   }
  return 0;
 }
};
}  // namespace online_dynamic_connectivity_internal

template <class M= void, std::size_t NODE_SIZE= 4'000'000>
class OnlineDynamicConnectivity {
 using T= typename online_dynamic_connectivity_internal::ValueOf<M>::type;
 using E= typename online_dynamic_connectivity_internal::EOf<M>::type;
 using Ett= online_dynamic_connectivity_internal::EulerTourTree<M, NODE_SIZE>;
 using LevelEdges= online_dynamic_connectivity_internal::LevelEdges;
 int N;
 std::vector<std::uint64_t> xval;  // 頂点ごとの、生きている非木辺の乱数の xor
 std::vector<Ett> ett;
 std::vector<LevelEdges> adj;
 std::uint64_t rng;
 static std::uint64_t mix(std::uint64_t z) {
  z= (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z= (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  return z ^ (z >> 31);
 }
 // 辺 (x, y) の乱数の値。同じ組には同じ値になるので、足すときと外すときで同じ値を引ける。
 std::uint64_t edge_random(int x, int y) const {
  if (x > y) std::swap(x, y);
  return mix(((std::uint64_t)(unsigned)x << 32 | (unsigned)y) ^ rng);
 }
 // 非木辺としての (x, y) の値を両端の頂点から入れる。mx、my は段 0 の非木辺の印
 // (1 で付ける、0 で外す、-1 でそのまま)。
 void xor_edge(int x, int y, int mx= -1, int my= -1) {
  const std::uint64_t v= edge_random(x, y);
  ett[0].xor_vertex(x, v, mx), ett[0].xor_vertex(y, v, my);
 }
 void replace(int x, int y, int level) {
  for (int k= 0; k < level; ++k) ett[k].cut(x, y);
  if (!ett[0].xor_tree(x)) return;  // 渡る非木辺が無いので、段の探索と段の上げを省く
  for (int k= level, loop= true; k-- && loop;) {
   if (ett[k].tree_size(x) > ett[k].tree_size(y)) std::swap(x, y);
   ett[k].hilevel_edges(x, [&](int s, int d) { ett[k + 1].link(s, d, true); });
   ett[k].subedges(x, [&](int s) {
    for (int d; adj[k].pop(s, d);) {
     if (adj[k].count(s) == 0) ett[k].subedge_set(s, 0);
     if (adj[k].count(d) == 0) ett[k].subedge_set(d, 0);
     if (ett[k].connected(s, d)) {
      if (adj[k + 1].count(s) == 0) ett[k + 1].subedge_set(s, 1);
      if (adj[k + 1].count(d) == 0) ett[k + 1].subedge_set(d, 1);
      adj[k + 1].insert(s, d);
     } else {
      xor_edge(s, d);  // 森の辺になるので、非木辺としての値を外す
      for (int kk= k + 1; kk--;) ett[kk].link(s, d, kk == k);
      return loop= false, true;
     }
    }
    return false;
   });
  }
 }

 public:
 explicit OnlineDynamicConnectivity(int n): N(n), xval(n, 0) {
  Ett::attach_vertex_values(xval.data());
  ett.emplace_back(N), adj.emplace_back(N);
  const std::uint64_t t= (std::uint64_t)std::chrono::steady_clock::now().time_since_epoch().count();
  rng= mix(t ^ (std::uint64_t)(std::uintptr_t)this);
 }
 void link(int x, int y) {
  if (ett[0].connected(x, y)) {
   // 同じ組の非木辺がすでにあるときは捨てるので、そのときは印も値も変えない。
   // 印は 1 で付け、-1 でそのまま (0 は外すなので、ここでは使わない)。
   const int mx= adj[0].count(x) == 0 ? 1 : -1, my= adj[0].count(y) == 0 ? 1 : -1;
   if (adj[0].insert(x, y)) xor_edge(x, y, mx, my);
  } else ett[0].link(x, y, true);
 }
 void cut(int x, int y) {
  const int m= int(ett.size());
  for (int k= 0; k < m; ++k)
   if (adj[k].has(x, y)) {
    adj[k].erase(x, y);
    const int mx= adj[k].count(x) == 0 ? 0 : -1, my= adj[k].count(y) == 0 ? 0 : -1;
    if (k) {
     if (mx >= 0) ett[k].subedge_set(x, 0);
     if (my >= 0) ett[k].subedge_set(y, 0);
     xor_edge(x, y);
    } else xor_edge(x, y, mx, my);
    return;
   }
  for (int k= m; k--;)
   if (ett[k].edge_exist(x, y)) {
    if (k + 1 == m) ett.emplace_back(N), adj.emplace_back(N);
    replace(x, y, k + 1);
   }
 }
 const T& operator[](int x) { return ett[0][x]; }
 const T& get(int x) { return ett[0].get(x); }
 void set(int x, T val) { ett[0].set(x, val); }
 int size(int x) { return int(ett[0].tree_size(x)); }
 T prod(int x) { return ett[0].prod_tree(x); }
 void apply(int x, E v) { ett[0].apply_tree(x, v); }
 bool connected(int x, int y) { return ett[0].connected(x, y); }
};
