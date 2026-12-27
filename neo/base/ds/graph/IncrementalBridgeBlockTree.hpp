#pragma once
// 辺を 1 本ずつ足しながら、二辺連結成分 (2ECC) を 1 点に縮めた橋ブロック木を保つ。
//   IncrementalBridgeBlockTree<M>: 道の上のブロックの値の積と、道の上の橋の本数を答える。
//     M は可換なモノイド (using T、static T ti()、static T op(T, T)、using commute)。
//     群 (static T inv(T)) なら、頂点の値を add_vertex/set_vertex で動かせる。
//   add_edge は自己ループと多重辺も受ける。u と v が同じ木にあるときは、その道の頂点を 1 つの
//   2ECC に縮める (OI Wiki の LCT の章の、二辺連結成分を縮約する形)。辺の削除は受けないので、
//   削除がある問題は操作を逆順にして、削除を add_edge に読み替える。
// 節は 1 始まりで、0 番を番兵にする。親は LinkCutTree と同じ符号つきの int で持つ (正: splay の親、
// 負: 道の親、0: なし)。縮約した節は splay の部分木ごと木から外すので、以後の操作は union-find の
// find で代表に読み替える。1 頂点は 1 回しか縮まないので、add_edge はならし O(log N) で、
// 縮約の走査は全体で O(N) になる。
// 記録は algo-notes の notes/dynamic-bridge-block-tree.md。
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/ds/tree/LinkCutTree.hpp"

namespace incremental_bridge_block_tree_internal {
template <class T>
using Vec = std::vector<T, alloc_internal::AllocNoInit<T>>;
}  // namespace incremental_bridge_block_tree_internal

template <class M = void>
class IncrementalBridgeBlockTree {
 static_assert(Monoid<M>, "IncrementalBridgeBlockTree requires a monoid");
 static_assert(Commutative<M>, "IncrementalBridgeBlockTree requires a commutative monoid");
 using T = typename M::T;
 struct Node {
  int ch[2] = {0, 0};
  int par = 0;
  int dsu = 0;
  int bsize = 1;
  int cnt = 1;
  bool rev = false;
  T val = M::ti(), sum = M::ti();
 };
 incremental_bridge_block_tree_internal::Vec<Node> t;
 incremental_bridge_block_tree_internal::Vec<int> stk;
 incremental_bridge_block_tree_internal::Vec<T> own;
 int n, bridges_ = 0;
 // 2ECC の union-find。代表はそのブロックの節そのもの。
 [[gnu::always_inline]] int find(int v) {
  int r = v;
  while (t[r].dsu != r) r = t[r].dsu;
  while (t[v].dsu != r) {
   int nxt = t[v].dsu;
   t[v].dsu = r;
   v = nxt;
  }
  return r;
 }
 [[gnu::always_inline]] void pull(int x) {
  Node& a = t[x];
  a.cnt = t[a.ch[0]].cnt + 1 + t[a.ch[1]].cnt;
  a.sum = M::op(M::op(t[a.ch[0]].sum, a.val), t[a.ch[1]].sum);
 }
 // 反転は旗だけ立て、ch の入れ替えは push で行う。
 [[gnu::always_inline]] void reverse(int x) { t[x].rev ^= 1; }
 [[gnu::always_inline]] void push(int x) {
  if (t[x].rev) std::swap(t[x].ch[0], t[x].ch[1]), reverse(t[x].ch[0]), reverse(t[x].ch[1]), t[x].rev = false;
 }
 // 回転では x の部分木が p の前の部分木と同じになるので、x の集約を p から写してから p だけ求め直す。
 [[gnu::always_inline]] void rotate(int x) {
  Node& a = t[x];
  int p = a.par, g = t[p].par, d = t[p].ch[1] == x, b = a.ch[d ^ 1];
  t[p].ch[d] = b;
  t[a.ch[d ^ 1]].par = p;
  a.ch[d ^ 1] = p, t[p].par = x, a.par = g;
  if (g > 0) t[g].ch[t[g].ch[1] == p] = x;
  a.cnt = t[p].cnt;
  a.sum = t[p].sum;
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
   const auto [i, j, b, c] = link_cut_tree_internal::double_rotate(t, x, p, g);
   t[x].cnt = t[g].cnt, t[x].sum = t[g].sum, pull(i), pull(j);
  }
  push(x);
 }
 // x は代表。道の親を find で読み替えながら、根までの道を x の splay 木に積む。
 [[gnu::always_inline]] int access(int x) {
  splay(x);
  t[t[x].ch[1]].par = -x;
  t[x].ch[1] = 0;
  int last = x;
  while (int pp = -t[x].par) {
   int p = find(pp);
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
 // 木の根。x は代表。
 int root_(int x) {
  access(x);
  for (int y = x;;) {
   push(y);
   if (!t[y].ch[0]) {
    splay(y);
    return y;
   }
   y = t[y].ch[0];
  }
 }
 // x を splay の根とし、右の部分木 (道の x 以外) を x の 1 つのブロックに縮める。
 void condense_right(int x) {
  int r = t[x].ch[1];
  assert(r);
  t[x].ch[1] = 0;
  int top = 0, merged = 0;
  if (r) stk[top++] = r;
  while (top) {
   int w = stk[--top];
   t[w].dsu = x;
   t[x].bsize += t[w].bsize;
   t[x].val = M::op(t[x].val, t[w].val);
   ++merged;
   if (int c = t[w].ch[0]) stk[top++] = c;
   if (int c = t[w].ch[1]) stk[top++] = c;
  }
  bridges_ -= merged;
  pull(x);
 }
public:
 explicit IncrementalBridgeBlockTree(int n_): t(std::size_t(n_) + 2), stk(std::size_t(n_) + 2), n(n_) {
  t[0].cnt = 0;
  for (int i = 1; i <= n; ++i) t[i].dsu = i;
  if constexpr (Group<M>) own.assign(std::size_t(n_) + 1, M::ti());
 }
 int size() const { return n; }
 // 辺を 1 本足す。自己ループと多重辺もよい。
 void add_edge(int u, int v) {
  u = find(u + 1), v = find(v + 1);
  if (u == v) return;
  evert_(u);
  if (root_(v) != u) {
   t[u].par = -v;
   ++bridges_;
  } else {
   condense_right(u);
  }
 }
 // v の 2ECC の代表。同じ成分なら同じ値。
 [[gnu::always_inline]] int leader(int v) { return find(v + 1) - 1; }
 [[gnu::always_inline]] int block_size(int v) { return t[find(v + 1)].bsize; }
 [[gnu::always_inline]] bool two_edge_connected(int u, int v) { return find(u + 1) == find(v + 1); }
 [[gnu::always_inline]] bool connected(int u, int v) { return root_(find(u + 1)) == root_(find(v + 1)); }
 // 全体の橋の本数。
 int bridge_count() const { return bridges_; }
 // u-v の道の上の橋の本数。u と v は同じ木にあること。
 int bridges_on_path(int u, int v) {
  u = find(u + 1), v = find(v + 1);
  evert_(u);
  access(v);
  return t[t[v].ch[0]].cnt;
 }
 // u-v の道の上のブロックの値の積 (可換なので順は問わない)。u と v は同じ木にあること。
 T prod(int u, int v) {
  u = find(u + 1), v = find(v + 1);
  evert_(u);
  access(v);
  return M::op(t[t[v].ch[0]].sum, t[v].val);
 }
 // v のブロックの値。
 T get_block(int v) {
  int x = find(v + 1);
  splay(x);
  return t[x].val;
 }
 // v のブロックの値の代入。呼ぶ側がブロックの値を持つときに使う。
 void set_block(int v, T x) {
  int y = find(v + 1);
  splay(y);
  t[y].val = x;
  pull(y);
 }
 // 頂点 v の値を d だけ動かす。群のときだけ使える。
 template <bool G = Group<M>>
 void add_vertex(int v, T d) {
  static_assert(G, "\"add_vertex\" is not available");
  if constexpr (G) {
   own[v + 1] = M::op(own[v + 1], d);
   int x = find(v + 1);
   splay(x);
   t[x].val = M::op(t[x].val, d);
   pull(x);
  }
 }
 // 頂点 v の値を x にする。群のときだけ使える。
 template <bool G = Group<M>>
 void set_vertex(int v, T x) {
  static_assert(G, "\"set_vertex\" is not available");
  if constexpr (G) {
   T d = M::op(x, M::inv(own[v + 1]));
   own[v + 1] = x;
   int y = find(v + 1);
   splay(y);
   t[y].val = M::op(t[y].val, d);
   pull(y);
  }
 }
};

// 値を持たない版 (M = void)。判定と橋の本数だけを使う。
template <>
class IncrementalBridgeBlockTree<void> {
 struct Node {
  int ch[2] = {0, 0};
  int par = 0;
  int dsu = 0;
  int bsize = 1;
  int cnt = 1;
  bool rev = false;
 };
 incremental_bridge_block_tree_internal::Vec<Node> t;
 incremental_bridge_block_tree_internal::Vec<int> stk;
 int n, bridges_ = 0;
 [[gnu::always_inline]] int find(int v) {
  int r = v;
  while (t[r].dsu != r) r = t[r].dsu;
  while (t[v].dsu != r) {
   int nxt = t[v].dsu;
   t[v].dsu = r;
   v = nxt;
  }
  return r;
 }
 [[gnu::always_inline]] void pull(int x) { t[x].cnt = t[t[x].ch[0]].cnt + 1 + t[t[x].ch[1]].cnt; }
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
  a.cnt = t[p].cnt;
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
   const auto [i, j, b, c] = link_cut_tree_internal::double_rotate(t, x, p, g);
   t[x].cnt = t[g].cnt, pull(i), pull(j);
  }
  push(x);
 }
 [[gnu::always_inline]] int access(int x) {
  splay(x);
  t[t[x].ch[1]].par = -x;
  t[x].ch[1] = 0;
  int last = x;
  while (int pp = -t[x].par) {
   int p = find(pp);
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
   if (!t[y].ch[0]) {
    splay(y);
    return y;
   }
   y = t[y].ch[0];
  }
 }
 void condense_right(int x) {
  int r = t[x].ch[1];
  assert(r);
  t[x].ch[1] = 0;
  int top = 0, merged = 0;
  if (r) stk[top++] = r;
  while (top) {
   int w = stk[--top];
   t[w].dsu = x;
   t[x].bsize += t[w].bsize;
   ++merged;
   if (int c = t[w].ch[0]) stk[top++] = c;
   if (int c = t[w].ch[1]) stk[top++] = c;
  }
  bridges_ -= merged;
  pull(x);
 }
public:
 explicit IncrementalBridgeBlockTree(int n_): t(std::size_t(n_) + 2), stk(std::size_t(n_) + 2), n(n_) {
  t[0].cnt = 0;
  for (int i = 1; i <= n; ++i) t[i].dsu = i;
 }
 int size() const { return n; }
 void add_edge(int u, int v) {
  u = find(u + 1), v = find(v + 1);
  if (u == v) return;
  evert_(u);
  if (root_(v) != u) {
   t[u].par = -v;
   ++bridges_;
  } else {
   condense_right(u);
  }
 }
 [[gnu::always_inline]] int leader(int v) { return find(v + 1) - 1; }
 [[gnu::always_inline]] int block_size(int v) { return t[find(v + 1)].bsize; }
 [[gnu::always_inline]] bool two_edge_connected(int u, int v) { return find(u + 1) == find(v + 1); }
 [[gnu::always_inline]] bool connected(int u, int v) { return root_(find(u + 1)) == root_(find(v + 1)); }
 int bridge_count() const { return bridges_; }
 int bridges_on_path(int u, int v) {
  u = find(u + 1), v = find(v + 1);
  evert_(u);
  access(v);
  return t[t[v].ch[0]].cnt;
 }
};
