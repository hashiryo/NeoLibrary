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
  SubtreeAddLinkCutTree(int n, const Edges& edges, const std::vector<T>& a);  // 森の辺の列と値から O(N) で組む
  void set(int v, T x);
  T get(int v);
  void evert(int v);
  void link(int u, int v);
  void cut(int u, int v);
  bool connected(int u, int v);
  int root(int v);
  int parent(int v);
  int lca(int u, int v);  // 別の木なら -1
  T prod_tree(int v);
  T prod_subtree(int v, int p);
  void apply_subtree(int v, int p, const E& e);
};
```

`M` は可換群 (`using T`、`ti()`、`op(T, T)`、`using commute`、`inv(T)`) で、作用は長さを受ける `mp(T&, E, int)` と `cp(E&, E)`、それに作用の逆元 `inve(E)` を持ちます。作用の合成 `cp` が可換であるときは、構造に `using cp_commute` の印を書きます。印は `cp(a, b)` と `cp(b, a)` が同じになることの宣言で、[concepts](../../core/algebra/concepts.md) の `CpCommutative` がこの印を見ます。

印を付けた構造は、回転のときに遅延を子へ押さない形で回します。節は道の和 `val`、仮想の子の和 `vir`、補助木の全体の和 `sum`、全体に一様に掛かる遅延 `add` を持ちます。`vir` は `add` を掛ける前の値で持つので、仮想の子を道へ移すときも、道の子を仮想へ移すときも、遅延を掛け直す必要がありません。回転では、回す節 `x` が親 `p` と自分の遅延を合わせて引き受け、`p` は `x` の遅延の逆元を持つことで、`p` の側の値に `x` の遅延が掛からないようにします。access は道の親を splay したあと、`x` を 1 回回すだけで済ませます。回転でできる遅延の逆元が、その逆元を作った相手より下に来ることがあるので、この形は `cp` が可換であることを前提にします。

印を付けない構造は、道の遅延 `lz` と仮想の子への遅延 `vir_lz` の 2 本を持ち、回転のたびに遅延を子へ押す形で回します。仮想の子の値は、自分に掛かった `vir_lz` を含まない形で持つので、仮想へ移すときは `-vir_lz` を当て、仮想から取るときは `+vir_lz` を当ててから `vir` から引きます。こちらは `cp` が可換でない作用も扱えます (アフィンの作用 `v -> a v + b` など)。印を付けてよいのは、`cp` が可換な作用だけです。印を付けずに可換な作用を渡しても答えは合いますが、回転のたびに遅延を押す分だけ遅くなります。同じケースの手元の時間は、印を付けた形が印を付けない形の 0.61〜0.79 倍でした。

部分木への作用を使わないなら、節が小さい [SubtreeLinkCutTree](LinkCutTree.md) のほうが 1.8 倍ほど速いです。逆元の無いモノイド (最小値など) の部分木の積には [EulerTourTree](EulerTourTree.md) を使います。

どちらの形でも、`get(v)` は根までの未適用の遅延 (仮想の親に残ったものを含む) をすべて当てた値を返します。すべての操作は O(log N) です。

部分木の問いと作用は、辺 (v, p) を切った v の側を扱います。`access(p)` のあと v を splay し、v が p の子なら v の補助木の全体を、v が p の親なら全体から p の側を除いたものを使います。根を付け替えないので、`prod_subtree`、`apply_subtree`、`connected` は木の根を変えません。`cut` は、親の側の木の根を変えず、子の側の木の根を、切った辺の端にします。辺の列から組んだ直後の根は決めていないので、根を使うなら先に `evert` してください。辺 (v, p) が存在することを前提にした 2 引数の形です。`prod_subtree(v, p)` と `apply_subtree(v, p, e)` は、その辺を親子として見たときの v の側の部分木を扱います。
