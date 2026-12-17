---
title: 部分木への作用付き Link-Cut Tree
documentation_of: ../../neo/base/ds/tree/SubtreeAddLinkCutTree.hpp
---

森の辺を切り貼りしながら、辺 (v, p) について p を親とした v の部分木の積を答え、その部分木に作用を当てる Link-Cut Tree です。

```cpp
template <class M>
class SubtreeAddLinkCutTree {
 public:
  explicit SubtreeAddLinkCutTree(int n);
  void set(int v, T x);
  T get(int v);
  void evert(int v);
  void link(int u, int v);
  void cut(int u, int v);
  bool connected(int u, int v);
  int root(int v);
  int parent(int v);
  int lca(int u, int v);
  T prod_tree(int v);
  T prod_subtree(int v, int p);
  void apply_subtree(int v, int p, const E& e);
};
```

`M` は可換群 (`using T`、`ti()`、`op(T, T)`、`using commute`、`inv(T)`) で、作用は長さを受ける `mp(T&, E, int)` と `cp(E&, E)`、それに作用の逆元 `inve(E)` を持ちます。回転のときに遅延を子へ押さず、その場で受け渡しと打ち消しをするため、作用の合成は可換であることが前提です (`cp(a, b)` と `cp(b, a)` が同じになること)。

節は道の和 `val`、仮想の子の和 `vir`、補助木の全体の和 `sum`、全体に一様に掛かる遅延 `add` を持ちます。`vir` は `add` を掛ける前の値で持つので、仮想の子を道へ移すときも、道の子を仮想へ移すときも、遅延を掛け直す必要がありません。回転では、回す節 `x` が親 `p` と自分の遅延を合わせて引き受け、`p` は `x` の遅延の逆元を持つことで、`p` の側の値に `x` の遅延が掛からないようにします。access は道の親を splay したあと、`x` を 1 回回すだけで済ませます。

部分木の問いと作用は、辺 (v, p) を切った v の側を扱い、そのあとその木の根を v にします。すべての操作は O(log N) です。

辺 (v, p) が存在することを前提にした 2 引数の形です。`prod_subtree(v, p)` と `apply_subtree(v, p, e)` は、その辺を親子として見たときの v の側の部分木を扱います。
