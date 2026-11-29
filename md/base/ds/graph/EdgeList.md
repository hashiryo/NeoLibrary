---
title: 辺の列
documentation_of: ../../neo/base/ds/graph/EdgeList.hpp
---

辺を読むときの入れ物 (`EdgeList`)、辺の型 (`Edge`)、辺の並びを受ける口の判定 (`EdgeRange`) です。辺の型を決め打ちせず、要素を構造化束縛で 2 つの端点に分けられる並びなら何でもアルゴリズムに渡せます。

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
template <class R> concept EdgeRange;  // 辺の並び。要素を構造化束縛で 2 つの端点に分けられる、番号で引ける範囲
```

`EdgeList` は入力を読むときの入れ物で、アルゴリズムには並び (`g.es`) だけを渡します。`add_edge` はならし $O(1)$ で、0 始まりの番号を返すので、1 始まりの入力は呼ぶ側で `add_edge(a - 1, b - 1)` と直します。辺の型に 1 始まりを直す口 (`operator--`) は付けていません。

`Edge` はメンバが 2 つの struct なので、`auto [a, b] = e;` で端点に分けられます。今の Library の `Edge` は `std::pair` を継承していてメンバが基底にあるため、構造化束縛できません。

`EdgeRange` は、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` や、メンバが 2 つの自前の struct の並びを受けます。`int` の列 (親の列など) や、要素が 3 つの型は受けません。[HeavyLightDecomposition](../tree/HeavyLightDecomposition.md) のように辺の列と親の列の両方を受ける口で、取り違えないための判定です。

```cpp
EdgeList g(n);
for (int i = 0; i < m; ++i) {
  int a, b;
  scanf("%d %d", &a, &b);
  g.add_edge(a - 1, b - 1);  // 1 始まりの入力はここで直す
}
auto adj = adjacency_vertex(g.n, g.es, Dir::forward);  // アルゴリズムには並び (g.es) を渡す
```
