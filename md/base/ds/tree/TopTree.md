---
title: 自己調整 top tree
documentation_of: ../../neo/base/ds/tree/TopTree.hpp
---

森の辺を切り貼りしながら、部分木と道の積・作用を O(log N) で扱う自己調整 top tree です。道と部分木の両方を同時に動的に扱えるので、dynamic tree DP の土台になります。

```cpp
template <class M>
class TopTree {
 public:
  explicit TopTree(const std::vector<T>& a);
  int size() const;
  bool connected(int u, int v);
  void link(int u, int v);
  void cut(int u, int v);
  void evert(int v);
  void apply_subtree(int v, int p, const E& e);  // p を根としたときの v の部分木
  T prod_subtree(int v, int p);
  void apply_path(int u, int v, const E& e);
  T prod_path(int u, int v);
  T prod_all(int v);   // v を根とした木全体の積
  void set(int v, T x);
  T get(int v);
};
```

コピーと move ができます。コピーの手間は節の数に比例します。

## 受けるモノイド

**可換のとき**は、`using T`、`ti()`、`op(T, T)`、`using commute` を持ちます。作用 (`using E`、`mp(T&, E)` か `mp(T&, E, int)`、`cp(E&, E)`) があれば、`apply_subtree` と `apply_path` も使えます。`mp` の `int` は頂点の数で、0 のときは値を変えないようにしてください。作用の逆元は要りません (構造を変える前に遅延を降ろして子から再計算するため)。値の逆元も要りません。

**可換でないとき**は `commute` を書かず、和の側だけを足す `static T rake(T, T)` を足します。`op(a, b)` は a の後ろに b を並べた積です。作用は受けません。

```cpp
// 道の 1 次関数の合成と、道の和 (point_set_tree_path_composite_sum)。
using T = std::array<ZMod<998244353>, 4>;  // a, b, sx, sy
static T ti() { return {1, 0, 0, 0}; }
static T op(const T& x, const T& y) {
 return {x[0] * y[0], x[0] * y[1] + x[1], x[0] * y[2] + x[1] * y[3] + x[2], x[3] + y[3]};
}
static T rake(const T& x, const T& y) { return {1, 0, x[2] + y[2], x[3] + y[3]}; }
```

`op` は、並べた列の積 `a` と `b` を持ち、和の側 `sx` は前の積を掛けて足します。`rake` は同じ頂点にぶら下がる独立な 2 つの部分を合わせる演算で、`s` の側だけを足し、`a` と `b` の側は `ti()` の値にします。

## 中身

節は道の splay (`l`, `r`) と rake の splay (`h`) を 1 つの型で持ちます。可換のときは道の頂点数と積 (`len`, `sum`)、部分木の頂点数と積 (`cap`, `sub`)、道への遅延 `lzy`、部分木への遅延 `hzy` を持ちます。expose で x を根のクラスタにし、`x->h` が x の子の部分木 (rake) になります。節は `std::deque` に置くので、増えても番地が変わりません。

可換でないときは、節が前向きの積 (`sum`)、後ろ向きの積 (`rsum`)、クラスタ全体の前向きの和 (`whole`)、後ろ向きの和 (`rwhole`) を持ちます。反転は、前向きと後ろ向きの 2 つを入れ替えるだけで済みます (値の反転の操作は要りません)。`sub` は rake の節の和になります。道の節の和は、左のクラスタ、自分の値、自分の rake、右のクラスタの順に並べたものです。

道の継ぎ目の値は、積の側が `ti()` か和の側が `ti()` のどちらかであることが要ります。木を分割して元の頂点と辺の頂点を交互に並べる使い方なら満たされます。

## 使い方

`apply_subtree(v, p, e)` と `prod_subtree(v, p)` は、p を根としたときの v の部分木を扱います。p は v の隣でなくてもかまいません。p が v のときは木の全体です。`prod_all(v)` は v を根とした木全体の積で、可換のときも可換でないときも使えます。根を変えながら全体の積を知りたいときに使います。

辺に値がある問題は、辺を頂点にして木を分割します。元の頂点 v の値は `(1, 0, A[v], 1)`、辺 e の値は `(B[e], C[e], 0, 0)` です。辺の頂点を両端の元の頂点につなぐと、`prod_all(R)` の和の側が Σ_v P(R, v) になります。

```cpp
std::vector<M::T> a(2 * n - 1);
for (int v = 0; v < n; ++v) a[v] = {1, 0, A[v], 1};
for (int e = 0; e < n - 1; ++e) a[n + e] = {B[e], C[e], 0, 0};
TopTree<M> tt(a);
for (int e = 0; e < n - 1; ++e) {
 tt.link(n + e, u[e]);
 tt.link(n + e, v[e]);
}
tt.set(n + e, {b, c, 0, 0});        // 辺の関数の変更
auto s = tt.prod_all(r)[2];         // 根を r にした全体の和
```
