#pragma once
// 動的木 (Link-Cut Tree)。森の辺を切り貼りしながら、道の積と道への作用を O(log N) で答える。
//   LinkCutTree<M>: 道の積 (u から v への順、可換でなくてよい)。M は SegmentTree と同じモノイド
//     (using T、static T ti()、static T op(T, T))。作用 (using E、mp(T&, E) か mp(T&, E, int)、cp(E&, E)) があれば
//     道への作用も使える。mp の int は道の頂点の数。
//   SubtreeLinkCutTree<M>: 可換群 (using commute、static T inv(T)) を受け、辺 (v, p) について p を親とした
//     v の部分木の積を答える。
//   SubtreeAddLinkCutTree<M>: 部分木への作用と部分木の積を O(log N) で扱う。可換群で、作用は長さを受ける
//     mp(T&, E, int) と cp(E&, E)、作用の逆元 inve(E) を持つ。作用の合成 cp が可換であることの印 (using cp_commute) の
//     有無で中の形を選ぶ (下の節に詳しい)。
// 初めの森の辺が分かっているなら、コンストラクタに (n, 辺の列, 頂点の値の列) を渡すと O(N) で組める。
// 節は配列に置き、親は符号つきの int で持つ (正: splay の親、負: 道の親、0: なし)。頂点の番号は 1 始まりで、
// 0 番を番兵にする。回転では x の部分木が p の前の部分木と同じ区間になるので、x の集約を p から写してから
// p だけ求め直す。Library Checker の dynamic_tree_vertex_add_path_sum の首位 (chaihf の 270626) と
// dynamic_tree_vertex_set_path_composite の首位 (near1111 の 419210) の書き方を、一般のモノイドにした。
// 記録は algo-notes の notes/dynamic-tree.md。
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/util/alloc.hpp"

namespace link_cut_tree_internal {
struct Empty {};
// 1 MB 以上の確保は 2 MB 境界に寄せ、Linux では huge page を頼む。
template <class T>
using Vec = std::vector<T, alloc_internal::AllocNoInit<T>>;

// 森の辺の列から、葉を外していく順に、葉 v とその親 p について f(v, p) を呼ぶ (番号は 1 始まり)。v の子はどれも v より先に
// 出る。隣の頂点は番号の xor だけを持つので、隣接リストは作らない。
template <EdgeRange Edges, class F>
void hang(int n, const Edges& edges, F&& f) {
 struct D {
  int deg = 0, xr = 0;
 };
 std::vector<D> d(std::size_t(n) + 1);
 for (const auto& [a, b] : edges) {
  const int u = int(a) + 1, v = int(b) + 1;
  ++d[u].deg, ++d[v].deg, d[u].xr ^= v, d[v].xr ^= u;
 }
 for (int i = 1; i <= n; ++i)
  for (int v = i; d[v].deg == 1;) {
   const int p = d[v].xr;
   d[v].deg = 0, --d[p].deg, d[p].xr ^= v;
   f(v, p), v = p;
  }
}

// splay の 2 段の回転をまとめて行い、x を、親 p とその親 g の上に出す。番号だけをつなぎ替える。1 段ずつ 2 回回すと、途中の
// 形の集約と番号も書くことになる。返す i と j は、集約を作り直す節を作り直す順に並べたもの (x の集約は g の前の集約になる)、
// b と c は、p と g の子に移った節 (無ければ 0)。
struct DoubleRotation {
 int i, j, b, c;
};
template <class Nodes>
[[gnu::always_inline]] inline DoubleRotation double_rotate(Nodes& t, int x, int p, int g) {
 const int gg = t[g].par, d = t[p].ch[1] == x, e = t[g].ch[1] == p, b = t[x].ch[!d];
 t[p].ch[d] = b, t[b].par = p, t[p].par = x, t[x].par = gg, t[x].ch[!d] = p;
 if (gg > 0) t[gg].ch[t[gg].ch[1] == g] = x;
 if (d == e) {
  const int c = t[p].ch[!d];
  t[g].ch[d] = c, t[c].par = g, t[p].ch[!d] = g, t[g].par = p;
  return {g, p, b, c};
 }
 const int c = t[x].ch[d];
 t[g].ch[e] = c, t[c].par = g, t[x].ch[d] = g, t[g].par = x;
 return {p, g, b, c};
}

// 作用が頂点の数を受けるときだけ持つ、splay の部分木の節の数。
template <class M, bool = ActionLen<M>>
struct Count {};
template <class M>
struct Count<M, true> {
 int cnt = 1;
};
// 要る枚だけを持つ。使わないときは空になる。空のメンバを同じ型で 3 個並べると、同じ型の部分オブジェクトは
// 同じ番地を持てないので、節が 40 byte に膨らむ。1 個の構造体にまとめて 32 byte に収める。
template <class M, bool NC, bool AC>
struct Extra {};
template <class M>
struct Extra<M, true, false> {
 typename M::T rsum = M::ti();
};
template <class M>
struct Extra<M, false, true> {
 typename ActionOf<M>::type laz{};
 bool lazf = false;
 [[no_unique_address]] Count<M> len;
};
template <class M>
struct Extra<M, true, true> {
 typename M::T rsum = M::ti();
 typename ActionOf<M>::type laz{};
 bool lazf = false;
 [[no_unique_address]] Count<M> len;
};
template <class M>
struct Node {
 using T = typename M::T;
 using E = typename ActionOf<M>::type;
 static constexpr bool NC = !Commutative<M>;
 static constexpr bool AC = Action<M>;
 int ch[2] = {0, 0};
 int par = 0;
 bool rev = false;
 T val = M::ti(), sum = M::ti();
 [[no_unique_address]] Extra<M, NC, AC> ex;
};
}  // namespace link_cut_tree_internal

template <class M = void>
class LinkCutTree {
 using T = typename M::T;
 using E = typename ActionOf<M>::type;
 using Node = link_cut_tree_internal::Node<M>;
 static constexpr bool NC = !Commutative<M>;
 static constexpr bool AC = Action<M>;
 static constexpr bool LEN = ActionLen<M>;
 static_assert(!ActionMayFail<M>, "LinkCutTree does not take an action whose mp returns bool (Segment Tree Beats)");
 link_cut_tree_internal::Vec<Node> t;
 int n;
 [[gnu::always_inline]] void pull(int x) {
  Node& a = t[x];
  const auto fold = [&](int l, int r, const auto& sum) -> T {
   // 0 番の節は ti() なので、子の有無で分けずに op で畳める。写しに手間のかかる型では、無い子との演算を省く。
   if constexpr (!std::is_trivially_copyable_v<T>) {
    if (!l) return r ? M::op(a.val, sum(r)) : a.val;
    if (!r) return M::op(sum(l), a.val);
   }
   return M::op(M::op(sum(l), a.val), sum(r));
  };
  a.sum = fold(a.ch[0], a.ch[1], [&](int c) -> const T& { return t[c].sum; });
  if constexpr (LEN) a.ex.len.cnt = t[a.ch[0]].ex.len.cnt + 1 + t[a.ch[1]].ex.len.cnt;
  if constexpr (NC) a.ex.rsum = fold(a.ch[1], a.ch[0], [&](int c) -> const T& { return t[c].ex.rsum; });
 }
 // 反転は旗だけ立て、ch の入れ替えは push で行う。
 [[gnu::always_inline]] void reverse(int x) {
  if constexpr (NC) std::swap(t[x].sum, t[x].ex.rsum);
  t[x].rev ^= 1;
 }
 template <bool A = AC>
 [[gnu::always_inline]] void apply_to(int x, const E& e) {
  if constexpr (A) {
   if (!x) return;
   Node& a = t[x];
   int len = 1;
   if constexpr (LEN) len = a.ex.len.cnt;
   apply_action<M>(a.val, e, 1), apply_action<M>(a.sum, e, len);
   if constexpr (NC) apply_action<M>(a.ex.rsum, e, len);
   if (a.ex.lazf) M::cp(a.ex.laz, e);
   else a.ex.laz = e, a.ex.lazf = true;
  }
 }
 [[gnu::always_inline]] void push(int x) {
  Node& a = t[x];
  if (a.rev) {
   std::swap(a.ch[0], a.ch[1]);
   reverse(a.ch[0]), reverse(a.ch[1]);
   a.rev = false;
  }
  if constexpr (AC)
   if (a.ex.lazf) apply_to(a.ch[0], a.ex.laz), apply_to(a.ch[1], a.ex.laz), a.ex.lazf = false;
 }
 // x が y のあった所に上がるときに、y の集約を写す。
 [[gnu::always_inline]] void take(int x, int y) {
  t[x].sum = std::move(t[y].sum);
  if constexpr (NC) t[x].ex.rsum = std::move(t[y].ex.rsum);
  if constexpr (LEN) t[x].ex.len = t[y].ex.len;
 }
 // x は splay の親を持つ。回転しても x の部分木の区間は p の前の部分木と同じなので、集約は p から移す (p はすぐ作り直す)。
 [[gnu::always_inline]] void rotate(int x) {
  Node& a = t[x];
  int p = a.par, g = t[p].par, d = t[p].ch[1] == x, b = a.ch[d ^ 1];
  t[p].ch[d] = b;
  t[a.ch[d ^ 1]].par = p;
  a.ch[d ^ 1] = p, t[p].par = x, a.par = g;
  if (g > 0) t[g].ch[t[g].ch[1] == p] = x;
  take(x, p), pull(p);
 }
 [[gnu::always_inline]] void splay(int x) {
  for (int p; (p = t[x].par) > 0;) {
   int g = t[p].par;
   if (g <= 0) {
    push(p), push(x), rotate(x);
    break;
   }
   push(g), push(p), push(x);
   const auto [i, j, b, c] = link_cut_tree_internal::double_rotate(t, x, p, g);
   take(x, g), pull(i), pull(j);
  }
  push(x);
 }
 [[gnu::always_inline]] int access(int x) {
  splay(x);
  t[t[x].ch[1]].par = -x;
  t[x].ch[1] = 0;
  int last = x;
  while (int p = -t[x].par) {
   splay(p);
   t[t[p].ch[1]].par = -p;
   t[p].ch[1] = x;
   t[x].par = p;
   rotate(x);
   last = p;
  }
  if constexpr (AC) pull(x);
  return last;
 }
 [[gnu::always_inline]] void evert_(int x) { access(x), reverse(x); }
 int root_(int x) {
  access(x);
  for (int y = x;;) {
   push(y);
   if (!t[y].ch[0]) return splay(y), y;
   y = t[y].ch[0];
  }
 }
 int parent_(int v) {
  access(v);
  if (!t[v].ch[0]) return -1;
  int y = t[v].ch[0];
  push(y);
  while (t[y].ch[1]) y = t[y].ch[1], push(y);
  splay(y);
  return y;
 }
 // 同じ木なら、v への道を作ったあと u は木の一番上の節でなくなる。
 int lca_(int u, int v) {
  if (u == v) return u;
  access(u);
  const int w = access(v);
  return t[u].par ? w : 0;
 }

public:
 explicit LinkCutTree(int n_): t(std::size_t(n_) + 2), n(n_) {
  if constexpr (LEN) t[0].ex.len.cnt = 0;
 }
 // 森の辺の列 edges と頂点の値 a から組む。
 template <EdgeRange Edges>
 LinkCutTree(int n_, const Edges& edges, const std::vector<T>& a): LinkCutTree(n_) {
  for (int v = 0; v < n; ++v) init_value(v, a[v]);
  link_cut_tree_internal::hang(n, edges, [&](int v, int p) { t[v].par = -p; });
 }
 int size() const { return n; }
 // 1 点の値。前の作用は splay で配ってから読む。
 T get(int v) {
  int x = v + 1;
  splay(x);
  return t[x].val;
 }
 // 1 点の代入。
 void set(int v, T x) {
  int y = v + 1;
  splay(y);
  t[y].val = x;
  pull(y);
 }
 // 1 点の値を op で動かす (可換でなくてよい)。
 void mul(int v, const T& d) {
  int y = v + 1;
  splay(y);
  t[y].val = M::op(t[y].val, d);
  if constexpr (Commutative<M>) t[y].sum = M::op(t[y].sum, d);
  else pull(y);
 }
 // 初期の値を置く (splay しない)。
 void init_value(int v, T x) {
  int y = v + 1;
  t[y].val = x, t[y].sum = x;
  if constexpr (NC) t[y].ex.rsum = x;
 }
 // 初期の木を親の向きで張る。すべて仮想辺なので splay しない (v の親 p)。
 void init_parent(int v, int p) { t[v + 1].par = -(p + 1); }
 void evert(int v) { evert_(v + 1); }
 // u と v を結ぶ (u と v は別の木にあること)。
 void link(int u, int v) {
  u += 1, v += 1;
  evert_(u), t[u].par = -v;
 }
 // 辺 (u, v) を切る。仮想辺のときは、深い側の端が自分の道の根で、その道の親が浅い側の端になって
 // いるだけなので、道の親を消すだけでよい (回転も集約の計算も要らない)。道の上で隣り合っている
 // ときは、両端を splay すると深い側が浅い側の子になるので、そこで切り離す (near1111 の 419210)。
 // 道の親は浅い側に残す。
 void cut(int u, int v) {
  u += 1, v += 1;
  if (t[u].par == -v) {
   t[u].par = 0;
   return;
  }
  if (t[v].par == -u) {
   t[v].par = 0;
   return;
  }
  splay(u);
  if (t[u].par == -v) {
   t[u].par = 0;
   return;
  }
  splay(v);
  if (t[v].ch[0] == u) {
   t[u].par = t[v].par, t[v].par = 0, t[v].ch[0] = 0, pull(v);
  } else if (t[v].ch[1] == u) {
   t[u].par = 0, t[v].ch[1] = 0, pull(v);
  } else {
   assert(t[v].par == -u);
   t[v].par = 0;
  }
 }
 bool connected(int u, int v) {
  if (u == v) return true;
  // 同じ木なら、v への道を作ったあと u は木の一番上の節でなくなる。
  access(u + 1), access(v + 1);
  return t[u + 1].par != 0;
 }
 int root(int v) { return root_(v + 1) - 1; }
 // v の親 (根なら -1)。
 int parent(int v) {
  int r = parent_(v + 1);
  return r < 0 ? -1 : r - 1;
 }
 // u と v の lca。別の木なら -1。
 int lca(int u, int v) { return lca_(u + 1, v + 1) - 1; }
 // u から v への道の積 (道の順)。u と v は同じ木にあること。
 T prod(int u, int v) {
  u += 1, v += 1;
  evert_(u), access(v);
  if constexpr (AC) return t[v].sum;
  return M::op(t[t[v].ch[0]].sum, t[v].val);
 }
 // 道 u-v への作用。
 template <bool A = AC>
 void apply(int u, int v, const E& e) {
  static_assert(A, "\"apply\" is not available");
  if constexpr (A) u += 1, v += 1, evert_(u), access(v), apply_to(v, e);
 }
};

// 可換群を受け、辺 (v, p) で p を親とした v の部分木の積を答える。
// 節は、頂点の値と仮想の子の部分木の和を合わせた own と、splay の部分木の和 sum を持つ。頂点の値だけを使うのは get と set
// なので、別の配列に置き、T が 8 byte なら節を 32 byte に収める。access で右の子を仮想へ移すとき own に足し、仮想の子を
// 道へ入れるとき own から引く。cut と prod_subtree は、根を付け替えずに、辺のどちらの端が親かで場合を分ける。
template <class M>
class SubtreeLinkCutTree {
 using T = typename M::T;
 static_assert(Commutative<M> && Group<M>, "SubtreeLinkCutTree requires a commutative group (commute and inv)");
 struct Node {
  int ch[2] = {0, 0};
  int par = 0;
  bool rev = false;
  T own = M::ti(), sum = M::ti();
 };
 link_cut_tree_internal::Vec<Node> t;
 std::vector<T> val;
 int n;
 [[gnu::always_inline]] void pull(int x) {
  Node& a = t[x];
  a.sum = M::op(M::op(t[a.ch[0]].sum, a.own), t[a.ch[1]].sum);
 }
 // 反転は旗だけ立て、ch の入れ替えは push で行う。
 [[gnu::always_inline]] void push(int x) {
  Node& a = t[x];
  if (a.rev) std::swap(a.ch[0], a.ch[1]), t[a.ch[0]].rev ^= 1, t[a.ch[1]].rev ^= 1, a.rev = false;
 }
 [[gnu::always_inline]] void rotate(int x) {
  Node& a = t[x];
  int p = a.par, g = t[p].par, d = t[p].ch[1] == x, b = a.ch[d ^ 1];
  t[p].ch[d] = b, t[b].par = p;
  a.ch[d ^ 1] = p, t[p].par = x, a.par = g;
  if (g > 0) t[g].ch[t[g].ch[1] == p] = x;
  a.sum = t[p].sum;
  pull(p);
 }
 [[gnu::always_inline]] void splay(int x) {
  for (int p; (p = t[x].par) > 0;) {
   int g = t[p].par;
   if (g <= 0) {
    push(p), push(x), rotate(x);
    return;
   }
   push(g), push(p), push(x);
   const auto [i, j, b, c] = link_cut_tree_internal::double_rotate(t, x, p, g);
   t[x].sum = t[g].sum, pull(i), pull(j);
  }
  push(x);
 }
 [[gnu::always_inline]] int access(int x) {
  splay(x);
  int r = t[x].ch[1], last = x;
  t[x].own = M::op(t[x].own, t[r].sum), t[r].par = -x, t[x].ch[1] = 0;
  while (int p = -t[x].par) {
   splay(p);
   r = t[p].ch[1];
   t[p].own = M::op(M::op(t[p].own, t[r].sum), M::inv(t[x].sum)), t[r].par = -p;
   t[p].ch[1] = x, t[x].par = p;
   rotate(x);
   last = p;
  }
  return last;
 }
 // 辺 (x, y) の y までの道を作り、x を splay する。x が y の子なら true で、x の sum が x の側の和になる。
 // x が y の親なら false で、x の右の子が y だけになり、y の own が y の側の和になる。
 [[gnu::always_inline]] bool split(int x, int y) {
  access(y), splay(x);
  assert(t[x].par == -y || t[x].ch[1] == y);
  return t[x].par == -y;
 }

public:
 explicit SubtreeLinkCutTree(int n_): t(std::size_t(n_) + 1), val(std::size_t(n_), M::ti()), n(n_) {}
 // 森の辺の列 edges と頂点の値 a から組む。
 template <EdgeRange Edges>
 SubtreeLinkCutTree(int n_, const Edges& edges, const std::vector<T>& a): t(std::size_t(n_) + 1), val(a), n(n_) {
  for (int x = 1; x <= n; ++x) t[x].own = val[x - 1];
  link_cut_tree_internal::hang(n, edges, [&](int x, int p) { t[x].par = -p, t[p].own = M::op(t[p].own, t[x].own); });
  for (int x = 1; x <= n; ++x) t[x].sum = t[x].own;
 }
 int size() const { return n; }
 T get(int v) const { return val[v]; }
 // 1 点の値を d だけ動かす。
 void add(int v, T d) {
  int x = v + 1;
  access(x);
  val[v] = M::op(val[v], d), t[x].own = M::op(t[x].own, d), t[x].sum = M::op(t[x].sum, d);
 }
 void set(int v, T x) { add(v, M::op(M::inv(val[v]), x)); }
 void evert(int v) { access(v + 1), t[v + 1].rev ^= 1; }
 void link(int u, int v) {
  evert(u);
  u += 1, v += 1;
  access(v);
  t[u].par = -v, t[v].own = M::op(t[v].own, t[u].sum), t[v].sum = M::op(t[v].sum, t[u].sum);
 }
 void cut(int u, int v) {
  u += 1, v += 1;
  if (split(u, v)) {
   const T s = M::inv(t[u].sum);
   t[u].par = 0, t[v].own = M::op(t[v].own, s), t[v].sum = M::op(t[v].sum, s);
  } else {
   t[u].ch[1] = 0, t[v].par = 0;
   pull(u);
  }
 }
 bool connected(int u, int v) {
  if (u == v) return true;
  // 同じ木なら、v への道を作ったあと u は木の一番上の節でなくなる。
  access(u + 1), access(v + 1);
  return t[u + 1].par != 0;
 }
 int root(int v) {
  int x = v + 1;
  for (access(x); t[x].ch[0]; push(x)) x = t[x].ch[0];
  splay(x);
  return x - 1;
 }
 // v の親 (根なら -1)。
 int parent(int v) {
  int x = v + 1;
  access(x);
  if (!t[x].ch[0]) return -1;
  for (x = t[x].ch[0], push(x); t[x].ch[1]; push(x)) x = t[x].ch[1];
  splay(x);
  return x - 1;
 }
 // u と v の lca。別の木なら -1。同じ木なら、v への道を作ったあと u は木の一番上の節でなくなる。
 int lca(int u, int v) {
  if (u == v) return u;
  access(u + 1);
  const int w = access(v + 1);
  return t[u + 1].par ? w - 1 : -1;
 }
 // v の木の全体の積。
 T prod_tree(int v) {
  access(v + 1);
  return t[v + 1].sum;
 }
 // 辺 (v, p) について、p を親とした v の部分木の積。v と p は辺で結ばれていること。
 T prod_subtree(int v, int p) {
  int x = v + 1, y = p + 1;
  return split(x, y) ? t[x].sum : M::op(t[x].sum, M::inv(t[y].own));
 }
};

// 値を持たない森 (M = void)。連結性、根、親、lca と辺の切り貼りだけを使う。
template <>
class LinkCutTree<void> {
 struct Node {
  int ch[2] = {0, 0};
  int par = 0;
  bool rev = false;
 };
 link_cut_tree_internal::Vec<Node> t;
 int n;
 // 反転は旗だけ立て、ch の入れ替えは push で行う。
 [[gnu::always_inline]] void reverse(int x) { t[x].rev ^= 1; }
 [[gnu::always_inline]] void push(int x) {
  if (t[x].rev) std::swap(t[x].ch[0], t[x].ch[1]), reverse(t[x].ch[0]), reverse(t[x].ch[1]), t[x].rev = false;
 }
 [[gnu::always_inline]] void rotate(int x) {
  Node& a = t[x];
  int p = a.par, g = t[p].par, d = t[p].ch[1] == x, b = a.ch[d ^ 1];
  t[p].ch[d] = b;
  t[a.ch[d ^ 1]].par = p;
  a.ch[d ^ 1] = p, t[p].par = x, a.par = g;
  if (g > 0) t[g].ch[t[g].ch[1] == p] = x;
 }
 [[gnu::always_inline]] void splay(int x) {
  for (int p; (p = t[x].par) > 0;) {
   int g = t[p].par;
   if (g <= 0) {
    push(p), push(x), rotate(x);
    break;
   }
   push(g), push(p), push(x);
   link_cut_tree_internal::double_rotate(t, x, p, g);
  }
  push(x);
 }
 [[gnu::always_inline]] int access(int x) {
  splay(x);
  t[t[x].ch[1]].par = -x;
  t[x].ch[1] = 0;
  int last = x;
  while (int p = -t[x].par) {
   splay(p);
   t[t[p].ch[1]].par = -p;
   t[p].ch[1] = x;
   t[x].par = p;
   rotate(x);
   last = p;
  }
  return last;
 }
 [[gnu::always_inline]] void evert_(int x) { access(x), reverse(x); }
 int root_(int x) {
  access(x);
  for (int y = x;;) {
   push(y);
   if (!t[y].ch[0]) return splay(y), y;
   y = t[y].ch[0];
  }
 }
 int parent_(int v) {
  access(v);
  if (!t[v].ch[0]) return -1;
  int y = t[v].ch[0];
  push(y);
  while (t[y].ch[1]) y = t[y].ch[1], push(y);
  splay(y);
  return y;
 }
 // 同じ木なら、v への道を作ったあと u は木の一番上の節でなくなる。
 int lca_(int u, int v) {
  if (u == v) return u;
  access(u);
  const int w = access(v);
  return t[u].par ? w : 0;
 }

public:
 explicit LinkCutTree(int n_): t(std::size_t(n_) + 2), n(n_) {}
 // 森の辺の列 edges から組む。
 template <EdgeRange Edges>
 LinkCutTree(int n_, const Edges& edges): LinkCutTree(n_) {
  link_cut_tree_internal::hang(n, edges, [&](int v, int p) { t[v].par = -p; });
 }
 int size() const { return n; }
 // 初期の木を親の向きで張る (v の親 p)。すべて仮想辺なので splay しない。
 void init_parent(int v, int p) { t[v + 1].par = -(p + 1); }
 void evert(int v) { evert_(v + 1); }
 void link(int u, int v) {
  u += 1, v += 1;
  evert_(u), t[u].par = -v;
 }
 // 辺 (u, v) を切る。仮想辺なら道の親を消すだけ、道の上で隣り合っているなら両端を splay して
 // 深い側を浅い側から外す (集約が無いので pull は要らない)。
 void cut(int u, int v) {
  u += 1, v += 1;
  if (t[u].par == -v) {
   t[u].par = 0;
   return;
  }
  if (t[v].par == -u) {
   t[v].par = 0;
   return;
  }
  splay(u);
  if (t[u].par == -v) {
   t[u].par = 0;
   return;
  }
  splay(v);
  if (t[v].ch[0] == u) {
   t[u].par = t[v].par, t[v].par = 0, t[v].ch[0] = 0;
  } else if (t[v].ch[1] == u) {
   t[u].par = 0, t[v].ch[1] = 0;
  } else {
   assert(t[v].par == -u);
   t[v].par = 0;
  }
 }
 bool connected(int u, int v) {
  if (u == v) return true;
  // 同じ木なら、v への道を作ったあと u は木の一番上の節でなくなる。
  access(u + 1), access(v + 1);
  return t[u + 1].par != 0;
 }
 int root(int v) { return root_(v + 1) - 1; }
 int parent(int v) {
  int r = parent_(v + 1);
  return r < 0 ? -1 : r - 1;
 }
 // u と v の lca。別の木なら -1。
 int lca(int u, int v) { return lca_(u + 1, v + 1) - 1; }
};

// 部分木への作用と部分木の積を O(log N) で扱う Link-Cut Tree。
// 初めの森の辺が分かっているなら、コンストラクタに (n, 辺の列, 頂点の値の列) を渡すと O(N) で組める。
// M は可換群 (using commute、static T inv(T)) で、作用は長さを受ける mp(T&, E, int) と cp(E&, E)、
// それに作用の逆元 inve(E) を持つ。作用の合成 cp が可換であることの印 (using cp_commute) の
// 有無で、中の形を選ぶ。
// 印を持つ M は、回転で遅延を押さない形 (chaihf の 278245 の形) で回す。節は道の和 val、
// 仮想の子の和 vir、補助木の全体の和 sum と頂点数 sz、仮想の子の頂点数 vir_sz、補助木の
// 全体に一様に掛かる遅延 add を持つ。add は回転のときに押さず、x が p と x の両方を
// 引き受け (add を xa、p の add を pa として x は xa のあと pa)、p は inve(xa) で x の分を
// 打ち消す。仮想の子の和 vir は add を掛ける前の値で持つので、右の子を仮想へ移すときも、
// 仮想から道へ取るときも、遅延を掛け直す必要がない。access は道の親を splay して x を
// 1 回回す。回転でできる遅延の逆元が、その逆元を作った相手より下に来ることがあるので、
// この形は cp が可換であることを前提にする (印の無い M は下の押す形で回る)。
// 印を持たない M は、道の遅延 lz と仮想の子への遅延 vir_lz の 2 本を持ち、回転のたびに
// 遅延を子へ押す形 (416793 の形) で回す。こちらの形は、アフィンの作用 (v -> a v + b) の
// ように cp が可換でない作用も正しく扱える。
// どちらの形でも、get は根までの未適用の遅延 (仮想の親に残ったものを含む) をすべて
// 当てた値を返す。
// 記録は algo-notes の notes/heavy-algorithms.md。
template <class M>
class SubtreeAddLinkCutTree {
 using T = typename M::T;
 using E = typename M::E;
 // 作用の合成 cp が可換であることの印。これを持つ M は、回転で遅延を押さない形で回す。
 static constexpr bool CC = CpCommutative<M>;
 static constexpr bool CG = Commutative<M> && Group<M> && ActionLen<M> && requires(E e) { M::inve(e); };
 static_assert(CG, "SubtreeAddLinkCutTree requires a commutative group, a length action and its inverse");

 // 印を持つ M の節 (遅延は add の 1 本で、回転では押さない)。
 struct NodeNoPush {
  int ch[2] = {0, 0};
  int par = 0;  // 正: 補助木の親、負: -仮想の親、0: 親なし
  bool rev = false;
  T val = M::ti(), vir = M::ti(), sum = M::ti();
  E add{};
  int sz = 1, vir_sz = 0;
 };
 // 印を持たない M の節 (道の遅延 lz と仮想の子への遅延 vir_lz の 2 本)。
 struct Node {
  int ch[2] = {0, 0};
  int par = 0;
  bool rev = false;
  T val = M::ti(), sum = M::ti(), vir = M::ti();
  E lz{}, vir_lz{};
  bool lazf = false, virlzf = false;
  int sz = 1, vir_sz = 0;
 };
 using SelectedNode = std::conditional_t<CC, NodeNoPush, Node>;
 link_cut_tree_internal::Vec<SelectedNode> t;
 int n;

 // 節 x の補助木の全体 (道と仮想の子の部分木) の和。add は全体に一様に掛かる。
 [[gnu::always_inline]] void pull(int x) {
  if constexpr (CC) {
   NodeNoPush& a = t[x];
   a.sz = t[a.ch[0]].sz + t[a.ch[1]].sz + 1 + a.vir_sz;
   T base = M::op(M::op(t[a.ch[0]].sum, t[a.ch[1]].sum), M::op(a.val, a.vir));
   M::mp(base, a.add, a.sz);
   a.sum = base;
  } else {
   Node& a = t[x];
   a.sum = M::op(M::op(t[a.ch[0]].sum, a.val), M::op(a.vir, t[a.ch[1]].sum));
   a.sz = t[a.ch[0]].sz + 1 + a.vir_sz + t[a.ch[1]].sz;
  }
 }
 [[gnu::always_inline]] void reverse(int x) {
  if (!x) return;
  std::swap(t[x].ch[0], t[x].ch[1]), t[x].rev ^= 1;
 }
 [[gnu::always_inline]] void push(int x) {
  if constexpr (CC) {
   NodeNoPush& a = t[x];
   if (a.rev) reverse(a.ch[0]), reverse(a.ch[1]), a.rev = false;
  } else {
   Node& a = t[x];
   if (a.rev) reverse(a.ch[0]), reverse(a.ch[1]), a.rev = false;
   if (a.lazf) apply_all(a.ch[0], a.lz), apply_all(a.ch[1], a.lz), a.lazf = false;
  }
 }
 // 節 x の補助木の全体 (道の頂点と、その仮想の子の部分木) に e を当てる (押す形)。
 [[gnu::always_inline]] void apply_all(int x, const E& e) {
  if (!x) return;
  Node& a = t[x];
  M::mp(a.val, e, 1);
  M::mp(a.sum, e, a.sz);
  M::mp(a.vir, e, a.vir_sz);
  if (a.lazf) M::cp(a.lz, e);
  else a.lz = e, a.lazf = true;
  if (a.virlzf) M::cp(a.vir_lz, e);
  else a.vir_lz = e, a.virlzf = true;
 }
 // x を親 p の上へ回す。押さない形は add を押さず、x が p と x の両方を引き受け、p は x の分を打ち消す。
 [[gnu::always_inline]] void rotate(int x) {
  if constexpr (CC) {
   NodeNoPush& a = t[x];
   int p = a.par, g = t[p].par, d = t[p].ch[1] == x, c = a.ch[d ^ 1];
   E pa = t[p].add, xa = a.add;
   M::cp(a.add, pa);        // x: xa のあと pa
   t[p].add = M::inve(xa);  // p: xa を打ち消す
   if (c) M::cp(t[c].add, xa), M::mp(t[c].sum, xa, t[c].sz);
   t[p].ch[d] = c;
   if (c) t[c].par = p;
   a.ch[d ^ 1] = p, t[p].par = x, a.par = g;
   if (g > 0) t[g].ch[t[g].ch[1] == p] = x;
   pull(p);
  } else {
   Node& a = t[x];
   int p = a.par, g = t[p].par, d = t[p].ch[1] == x, b = a.ch[d ^ 1];
   t[p].ch[d] = b;
   if (b) t[b].par = p;
   a.ch[d ^ 1] = p, t[p].par = x, a.par = g;
   if (g > 0) t[g].ch[t[g].ch[1] == p] = x;
   a.sum = t[p].sum, a.sz = t[p].sz;
   pull(p);
  }
 }
 [[gnu::always_inline]] void splay(int x) {
  for (int p; (p = t[x].par) > 0;) {
   int g = t[p].par;
   if (g <= 0) {
    push(p), push(x), rotate(x);
    break;
   }
   push(g), push(p), push(x);
   const auto [i, j, b, c] = link_cut_tree_internal::double_rotate(t, x, p, g);
   if constexpr (CC) {  // rotate を 2 回したときの遅延をまとめて書く
    const E xa = t[x].add, pa = t[p].add, ga = t[g].add;
    E s = xa;
    M::cp(s, pa);
    const E ca = i == g ? pa : s;
    if (b) M::cp(t[b].add, xa), M::mp(t[b].sum, xa, t[b].sz);
    if (c) M::cp(t[c].add, ca), M::mp(t[c].sum, ca, t[c].sz);
    t[p].add = M::inve(xa), t[g].add = M::inve(ca), M::cp(s, ga), t[x].add = s;
   } else t[x].sum = t[g].sum, t[x].sz = t[g].sz;
   pull(i), pull(j);
  }
  push(x);
 }
 // x の右の子を仮想へ移し (c が新しい右の子)、仮想の遅延を釣り合わせる (押す形)。
 [[gnu::always_inline]] void set_r(int x, int c) {
  Node& a = t[x];
  if (int r = a.ch[1]; r) {
   t[r].par = -x;
   a.vir = M::op(a.vir, t[r].sum);
   a.vir_sz += t[r].sz;
   if (a.virlzf) apply_all(r, M::inve(a.vir_lz));
  }
  if (c) {
   if (a.virlzf) apply_all(c, a.vir_lz);
   a.vir = M::op(a.vir, M::inv(t[c].sum));
   a.vir_sz -= t[c].sz;
  }
  a.ch[1] = c;
 }
 // x から根までの道を露出する。押さない形は、道の親を splay したあとは x を 1 回回すだけでよい。
 [[gnu::always_inline]] int access(int x) {
  if constexpr (CC) {
   splay(x);
   int last = x;
   {
    int r = t[x].ch[1];
    t[x].ch[1] = 0;
    if (r) t[r].par = -x, t[x].vir = M::op(t[x].vir, t[r].sum), t[x].vir_sz += t[r].sz;
    pull(x);
   }
   while (int p = -t[x].par) {
    splay(p);
    {
     int r = t[p].ch[1];
     t[p].ch[1] = 0;
     if (r) t[r].par = -p, t[p].vir = M::op(t[p].vir, t[r].sum), t[p].vir_sz += t[r].sz;
    }
    // x を仮想から道へ取る。vir は仮想の子の和なので、x の和を真の和のまま引く。
    t[p].vir = M::op(t[p].vir, M::inv(t[x].sum));
    t[p].vir_sz -= t[x].sz;
    t[p].ch[1] = x;
    t[x].par = p;
    rotate(x);
    pull(x);
    last = p;
   }
   return last;
  } else {
   splay(x);
   set_r(x, 0);
   pull(x);
   int last = x;
   while (int p = -t[x].par) {
    splay(p);
    set_r(p, x);
    t[x].par = p;
    pull(p);
    splay(x);
    last = p;
   }
   pull(x);
   return last;
  }
 }
 [[gnu::always_inline]] void evert_(int x) { access(x), reverse(x); }

 int root_(int x) {
  access(x);
  for (int y = x;;) {
   push(y);
   if (!t[y].ch[0]) return splay(y), y;
   y = t[y].ch[0];
  }
 }
 int parent_(int v) {
  access(v);
  if (!t[v].ch[0]) return -1;
  int y = t[v].ch[0];
  push(y);
  while (t[y].ch[1]) y = t[y].ch[1], push(y);
  splay(y);
  return y;
 }
 // 同じ木なら、v への道を作ったあと u は木の一番上の節でなくなる。
 int lca_(int u, int v) {
  if (u == v) return u;
  access(u);
  const int w = access(v);
  return t[u].par ? w : 0;
 }
 // 辺 (x, y) の y までの道を作り、x を splay する。x が y の子なら true で、x の補助木の全体が x の側になる。
 // x が y の親なら false で、x の右の子が y だけになり、y の補助木 (y と y の仮想の子) が y の側になる。
 [[gnu::always_inline]] bool split(int x, int y) {
  access(y), splay(x);
  if constexpr (CC) pull(x);  // こちらの形の回転は、回した節の和を求め直さない
  assert(t[x].par == -y || t[x].ch[1] == y);
  return t[x].par == -y;
 }
 // 補助木の根 x の全体に e を当てる。
 [[gnu::always_inline]] void apply_root(int x, const E& e) {
  if constexpr (CC) M::cp(t[x].add, e), M::mp(t[x].sum, e, t[x].sz);
  else apply_all(x, e);
 }

 public:
 explicit SubtreeAddLinkCutTree(int n_): t(std::size_t(n_) + 1), n(n_) {
  // 0 番は番兵で、頂点を 1 つも持たない。
  t[0].sz = 0;
 }
 // 森の辺の列 edges と頂点の値 a から組む。
 template <EdgeRange Edges>
 SubtreeAddLinkCutTree(int n_, const Edges& edges, const std::vector<T>& a): SubtreeAddLinkCutTree(n_) {
  for (int x = 1; x <= n; ++x) t[x].val = a[x - 1];
  auto close = [&](int x) { t[x].sum = M::op(t[x].val, t[x].vir), t[x].sz = 1 + t[x].vir_sz; };
  link_cut_tree_internal::hang(n, edges, [&](int x, int p) {
   close(x);
   t[x].par = -p, t[p].vir = M::op(t[p].vir, t[x].sum), t[p].vir_sz += t[x].sz;
  });
  for (int x = 1; x <= n; ++x) close(x);
 }
 int size() const { return n; }
 T get(int v) {
  int x = v + 1;
  splay(x);
  if constexpr (CC) {
   // 根までの未適用の遅延を、深い側から順に当てる (補助木の親も仮想の親も同じ扱い)。
   T r = t[x].val;
   M::mp(r, t[x].add, 1);
   for (int y = x; int p = t[y].par;) {
    int a = p > 0 ? p : -p;
    M::mp(r, t[a].add, 1);
    y = a;
   }
   return r;
  } else {
   // 補助木の親の遅延は splay で x まで押し下げられているので、仮想の親に残った遅延を当てる。
   T r = t[x].val;
   for (int y = x; int p = t[y].par;) {
    if (p > 0) {
     if (t[p].lazf) M::mp(r, t[p].lz, 1);
     y = p;
    } else {
     if (t[-p].virlzf) M::mp(r, t[-p].vir_lz, 1);
     y = -p;
    }
   }
   return r;
  }
 }
 void set(int v, T x) {
  int y = v + 1;
  access(y);
  if constexpr (CC) {
   // 今の遅延を打ち消した値を置くと、外から見た値が x になる。
   T val = x;
   M::mp(val, M::inve(t[y].add), 1);
   t[y].val = val;
   pull(y);
  } else {
   t[y].val = x;
   pull(y);
  }
 }
 void evert(int v) { evert_(v + 1); }
 void link(int u, int v) {
  u += 1, v += 1;
  evert_(u), access(v);
  if constexpr (CC) {
   // u は v の仮想の子になる。v の遅延は u には掛からないので、打ち消してから真の和を足す。
   E inv = M::inve(t[v].add);
   M::cp(t[u].add, inv);
   M::mp(t[u].sum, inv, t[u].sz);
   t[v].vir = M::op(t[v].vir, t[u].sum);
   t[v].vir_sz += t[u].sz;
   t[u].par = -v;
   pull(v);
  } else {
   // u は v の仮想の子になる。v の仮想への遅延は u には掛からないので、u の値に
   // -vir_lz を当てて (遅延の基準をそろえて) から、真の和を vir に足す。
   T s = t[u].sum;
   if (t[v].virlzf) apply_all(u, M::inve(t[v].vir_lz));
   t[v].vir = M::op(t[v].vir, s);
   t[v].vir_sz += t[u].sz;
   t[u].par = -v;
   pull(v);
  }
 }
 void cut(int u, int v) {
  u += 1, v += 1;
  if (split(u, v)) {
   // u は v の仮想の子。外から見た値は v の仮想の遅延も当てたもの。
   T s = t[u].sum;
   if constexpr (CC) {
    apply_root(u, t[v].add);
   } else if (t[v].virlzf) {
    apply_all(u, t[v].vir_lz), s = t[u].sum;
   }
   t[v].vir = M::op(t[v].vir, M::inv(s)), t[v].vir_sz -= t[u].sz;
   t[u].par = 0;
   pull(v);
  } else {
   if constexpr (CC) apply_root(v, t[u].add);
   t[u].ch[1] = 0, t[v].par = 0;
   pull(u);
  }
 }
 bool connected(int u, int v) {
  if (u == v) return true;
  // 同じ木なら、v への道を作ったあと u は木の一番上の節でなくなる。
  access(u + 1), access(v + 1);
  return t[u + 1].par != 0;
 }
 int root(int v) { return root_(v + 1) - 1; }
 int parent(int v) {
  int r = parent_(v + 1);
  return r < 0 ? -1 : r - 1;
 }
 // u と v の lca。別の木なら -1。
 int lca(int u, int v) { return lca_(u + 1, v + 1) - 1; }
 // v の木の全体の和。
 T prod_tree(int v) {
  int x = v + 1;
  access(x);
  return t[x].sum;
 }
 // 辺 (v, p) について、p を親とした v の部分木の和。
 T prod_subtree(int v, int p) {
  int x = v + 1, y = p + 1;
  if (split(x, y)) {
   T r = t[x].sum;
   if constexpr (CC) M::mp(r, t[y].add, t[x].sz);
   else if (t[y].virlzf) M::mp(r, t[y].vir_lz, t[x].sz);
   return r;
  }
  T s = t[y].sum;
  if constexpr (CC) M::mp(s, t[x].add, t[y].sz);
  return M::op(t[x].sum, M::inv(s));
 }
 // 辺 (v, p) について、p を親とした v の部分木への作用。
 void apply_subtree(int v, int p, const E& e) {
  int x = v + 1, y = p + 1;
  if (split(x, y)) {
   // y の仮想の遅延 f はあとから当たるので、外から見て e が当たるように、f、e、f の逆の順に当てる (可換なら e だけでよい)。
   T old = t[x].sum;
   if constexpr (CC) {
    apply_root(x, e);
    t[y].vir = M::op(M::op(t[y].vir, M::inv(old)), t[x].sum);
   } else {
    if (t[y].virlzf) apply_all(x, t[y].vir_lz), old = t[x].sum;
    apply_all(x, e);
    t[y].vir = M::op(M::op(t[y].vir, M::inv(old)), t[x].sum);
    if (t[y].virlzf) apply_all(x, M::inve(t[y].vir_lz));
   }
   pull(y);
  } else {
   // 全体に当ててから、y の側だけ打ち消す。
   if constexpr (CC) {
    M::cp(t[x].add, e);
    apply_root(y, M::inve(e));
   } else {
    apply_all(t[x].ch[0], e);
    M::mp(t[x].val, e, 1), M::mp(t[x].vir, e, t[x].vir_sz);
    if (t[x].virlzf) M::cp(t[x].vir_lz, e);
    else t[x].vir_lz = e, t[x].virlzf = true;
   }
   pull(x);
  }
 }
};
