#pragma once
// 部分木への作用と部分木の積を O(log N) で扱う Link-Cut Tree (chaihf の 278245 の形)。
// 節は道の和 val、仮想の子の和 vir、補助木の全体の和 sum と頂点数 sz、仮想の子の頂点数 vir_sz、
// 補助木の全体に一様に掛かる遅延 add を持つ。add は回転のときに押さず、x が p と x の両方を
// 引き受け (add を xa、p の add を pa として x は xa のあと pa)、p は inve(xa) で x の分を打ち消す。
// 仮想の子の和 vir は add を掛ける前の値で持つので、右の子を仮想へ移すときも、仮想から道へ
// 取るときも、遅延を掛け直す必要がない。access は道の親を splay して x を 1 回回す。
// M は可換群 (using commute、static T inv(T)) で、作用は長さを受ける mp(T&, E, int) と cp(E&, E)、
// それに作用の逆元 inve(E) を持つ。遅延を押さずに付け替える都合で、作用の合成は可換であること
// (cp(a, b) と cp(b, a) が同じになること) を前提にする。
// 記録は algo-notes の notes/heavy-algorithms.md。
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"

namespace subtree_add_lct_internal {
// 1 MB 以上の確保は 2 MB 境界に寄せ、Linux では huge page を頼む。
template <class T>
using Vec = std::vector<T, alloc_internal::AllocNoInit<T>>;
}  // namespace subtree_add_lct_internal

template <class M>
class SubtreeAddLinkCutTree {
 using T = typename M::T;
 using E = typename M::E;
 static constexpr bool CG = Commutative<M> && Group<M> && ActionLen<M> && requires(E e) { M::inve(e); };
 static_assert(CG, "SubtreeAddLinkCutTree requires a commutative group, a length action and its inverse");

 struct Node {
  int ch[2] = {0, 0};
  int par = 0;  // 正: 補助木の親、負: -仮想の親、0: 親なし
  bool rev = false;
  T val = M::ti(), vir = M::ti(), sum = M::ti();
  E add{};
  int sz = 1, vir_sz = 0;
 };
 subtree_add_lct_internal::Vec<Node> t;
 int n;

 // 節 x の補助木の全体 (道と仮想の子の部分木) の和。add は全体に一様に掛かる。
 [[gnu::always_inline]] void pull(int x) {
  Node& a = t[x];
  a.sz = t[a.ch[0]].sz + t[a.ch[1]].sz + 1 + a.vir_sz;
  T base = M::op(M::op(t[a.ch[0]].sum, t[a.ch[1]].sum), M::op(a.val, a.vir));
  M::mp(base, a.add, a.sz);
  a.sum = base;
 }
 [[gnu::always_inline]] void reverse(int x) {
  if (!x) return;
  std::swap(t[x].ch[0], t[x].ch[1]), t[x].rev ^= 1;
 }
 [[gnu::always_inline]] void push(int x) {
  Node& a = t[x];
  if (a.rev) reverse(a.ch[0]), reverse(a.ch[1]), a.rev = false;
 }
 // x を親 p の上へ回す。add は押さず、x が p と x の両方を引き受け、p は x の分を打ち消す。
 [[gnu::always_inline]] void rotate(int x) {
  Node& a = t[x];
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
 }
 [[gnu::always_inline]] void splay(int x) {
  for (int p; (p = t[x].par) > 0;) {
   int g = t[p].par;
   if (g <= 0) {
    push(p), push(x), rotate(x);
    break;
   }
   push(g), push(p), push(x);
   if ((t[g].ch[1] == p) == (t[p].ch[1] == x)) rotate(p), rotate(x);
   else rotate(x), rotate(x);
  }
  push(x);
 }
 // x から根までの道を露出する。道の親を splay したあとは x を 1 回回すだけでよい。
 [[gnu::always_inline]] int access(int x) {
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
 int lca_(int u, int v) {
  if (u == v) return u;
  access(u);
  return access(v);
 }

 public:
 explicit SubtreeAddLinkCutTree(int n_): t(std::size_t(n_) + 2), n(n_) {
  // 0 番は番兵で、頂点を 1 つも持たない。
  t[0].sz = 0, t[0].vir_sz = 0;
 }
 int size() const { return n; }
 T get(int v) {
  int x = v + 1;
  splay(x);
  // 根までの未適用の遅延を、深い側から順に当てる (補助木の親も仮想の親も同じ扱い)。
  T r = t[x].val;
  M::mp(r, t[x].add, 1);
  for (int y = x; int p = t[y].par;) {
   int a = p > 0 ? p : -p;
   M::mp(r, t[a].add, 1);
   y = a;
  }
  return r;
 }
 void set(int v, T x) {
  int y = v + 1;
  access(y);
  // 今の遅延を打ち消した値を置くと、外から見た値が x になる。
  T val = x;
  M::mp(val, M::inve(t[y].add), 1);
  t[y].val = val;
  pull(y);
 }
 void evert(int v) { evert_(v + 1); }
 void link(int u, int v) {
  u += 1, v += 1;
  evert_(u), access(v);
  // u は v の仮想の子になる。v の遅延は u には掛からないので、打ち消してから真の和を足す。
  E inv = M::inve(t[v].add);
  M::cp(t[u].add, inv);
  M::mp(t[u].sum, inv, t[u].sz);
  t[v].vir = M::op(t[v].vir, t[u].sum);
  t[v].vir_sz += t[u].sz;
  t[u].par = -v;
  pull(v);
 }
 void cut(int u, int v) {
  u += 1, v += 1;
  evert_(u), access(v);
  assert(t[v].ch[0] == u && t[u].ch[1] == 0);
  // u の側はこれまで v の遅延の下にあったので、その分を u の値に移してから切る。
  M::cp(t[u].add, t[v].add);
  M::mp(t[u].sum, t[v].add, t[u].sz);
  t[v].ch[0] = 0, t[u].par = 0;
  pull(v);
 }
 bool connected(int u, int v) { return root_(u + 1) == root_(v + 1); }
 int root(int v) { return root_(v + 1) - 1; }
 int parent(int v) {
  int r = parent_(v + 1);
  return r < 0 ? -1 : r - 1;
 }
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
  access(x), reverse(x), access(y);
  T r = t[x].sum;
  M::mp(r, t[y].add, t[x].sz);
  return r;
 }
 // 辺 (v, p) について、p を親とした v の部分木への作用。
 void apply_subtree(int v, int p, const E& e) {
  int x = v + 1, y = p + 1;
  access(x), reverse(x), access(y);
  M::cp(t[x].add, e);
  M::mp(t[x].sum, e, t[x].sz);
 }
};
