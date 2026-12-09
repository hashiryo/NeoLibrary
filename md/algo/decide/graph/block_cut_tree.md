---
title: block-cut 木
documentation_of: ../../neo/algo/decide/graph/block_cut_tree.hpp
---

無向グラフの二重連結成分 (関節点で分けた成分) の塊と、元の頂点を結ぶ森を作ります。

```cpp
struct BlockCutTree {
  int n;                               // 木の頂点の数
  std::vector<std::array<int, 2>> es;  // 木の辺 (塊と元の頂点を結ぶ)
};
template <EdgeRange Es>
BlockCutTree block_cut_tree(int n, const Es& es);
```

頂点は 0 から n - 1 の番号で、`es` は無向辺 {a, b} の列です。要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../../base/core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。多重辺はあってもかまいません。自己ループは塊を作らず、自己ループだけを持つ頂点は孤立点にしません (辺があるので。今の Library と同じ扱いです)。

返す木の頂点は、0 以上 n 未満が元の頂点で、n 以上が塊です。木の辺は塊と、その成分に入る元の頂点を結びます。辺を持たない頂点には、その頂点だけの塊を作ります。塊の番号は n から順に、[二重連結成分分解](biconnected_components.md) が成分を出す順に振り、孤立点の塊は最後に頂点の番号の順で振ります。今の Library の `block_cut_tree` も塊を n から振って孤立点を最後にしますが、成分を出す順が違うので、塊の番号そのものは一致しません。

`es` は EdgeRange なので、そのまま [隣接](../../../base/core/graph/adjacency.md) の `adjacency_vertex` などに渡せます。計算量は頂点と辺の数の和に比例します。

```cpp
std::vector<std::array<int, 2>> es = {{0, 1}, {1, 2}, {2, 0}, {2, 3}};

auto bct = block_cut_tree(4, es);  // 塊 {0, 1, 2} と塊 {2, 3}
auto adj = adjacency_vertex(bct.n, bct.es, Dir::both);
for (int b = 4; b < bct.n; ++b)     // 塊は n 以上
  for (int v : adj[b]) { /* 塊 b に入る元の頂点 */ }
for (int v = 0; v < 4; ++v)
  for (int b : adj[v]) { /* 元の頂点 v が入る塊 */ }
```

## 中身

中は [二重連結成分分解](biconnected_components.md) の核 (次数 1 の頂点の剥がしと、Hopcroft–Tarjan の DFS) をそのまま呼び、成分の頂点の列を塊の辺に直します。自己ループは `biconnected_components` が受けないので、自己ループがあるときだけ、除いた辺の列を作って渡します。成分の頂点の並びは決まっていません。塊の番号は成分を出す順に振るので、今の Library の DFS が塊を作る順とは違います。
