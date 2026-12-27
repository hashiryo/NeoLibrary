#pragma once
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
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/ds/tree/LinkCutTree.hpp"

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
