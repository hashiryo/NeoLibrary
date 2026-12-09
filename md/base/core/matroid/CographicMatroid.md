---
title: グラフ的マトロイドの双対
documentation_of: ../../../neo/base/core/matroid/CographicMatroid.hpp
---

辺の集合 $I$ のうち、$G$ から $I$ を取り除いても連結成分の数が変わらないものを独立とするマトロイドです (グラフ的マトロイドの双対)。要素は $n$ 頂点のグラフの辺で、多重辺と自己ループがあってもかまいません。

```cpp
template <EdgeRange Es>
CographicMatroid(int n, const Es& edges);
```

辺の列は、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。`build` は $O(n + m)$、`can_add` と `can_exchange` は $O(1)$ です。

## 中身

`build` は $G$ から $I$ を取り除いたグラフの DFS の森を作り、lowlink で橋を求めます。`can_add(x)` は x が橋でないことで、`can_exchange(y, x)` は、x が橋なら x の下側の頂点の部分木に y の両端のちょうど一方が入るかを見ます。
