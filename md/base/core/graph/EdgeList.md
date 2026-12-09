---
title: 辺の列
documentation_of: ../../neo/base/core/graph/EdgeList.hpp
---

辺を読むときの入れ物 (`EdgeList`) と、辺の型 (`Edge`) です。辺の並びを受ける口の判定 (`EdgeRange`) は [辺の並びの判定](EdgeRange.md) にあります。アルゴリズムには、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます。

```cpp
struct Edge {
  int u, v;
  int to(int x) const;  // 両端の XOR。x が u なら v、v なら u
};
struct EdgeList {
  int n;                 // 頂点の数
  std::vector<Edge> es;  // 辺の列
  EdgeList();                    // 空 (n = 0)
  explicit EdgeList(int n);      // 頂点の数だけ決める
  EdgeList(int n, std::size_t m);  // 辺を m 個ぶん確保する
  int add_edge(int u, int v);    // 辺を足して、その番号 (0 始まり) を返す
};
```

`EdgeList` は入力を読むときの入れ物で、アルゴリズムには並び (`g.es`) だけを渡します。`add_edge` はならし $O(1)$ で、0 始まりの番号を返すので、1 始まりの入力は呼ぶ側で `add_edge(a - 1, b - 1)` と直します。辺の型に 1 始まりを直す口 (`operator--`) は付けていません。

`Edge` はメンバが 2 つの struct なので、`auto [a, b] = e;` で端点に分けられます。今の Library の `Edge` は `std::pair` を継承していてメンバが基底にあるため、構造化束縛できません。

アルゴリズムのヘッダは、このヘッダではなく [辺の並びの判定](EdgeRange.md) のヘッダを include します。`Edge` と `EdgeList` は、辺の型を使う所 (入力の読み込みや、辺の列を自分で組む所) だけに付いてきます。

```cpp
EdgeList g(n);
for (int i = 0; i < m; ++i) {
  int a, b;
  scanf("%d %d", &a, &b);
  g.add_edge(a - 1, b - 1);  // 1 始まりの入力はここで直す
}
auto adj = adjacency_vertex(g.n, g.es, Dir::forward);  // アルゴリズムには並び (g.es) を渡す
```
