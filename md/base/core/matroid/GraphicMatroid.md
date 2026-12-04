---
title: グラフ的マトロイド
documentation_of: ../../../neo/base/core/matroid/GraphicMatroid.hpp
---

閉路を含まない辺の集合 (森) を独立とするマトロイドです。要素は $n$ 頂点のグラフの辺で、多重辺と自己ループがあってもかまいません。

```cpp
template <EdgeRange Es>
GraphicMatroid(int n, const Es& edges);
```

辺の列は、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../ds/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。`build` は $O(n + |I|)$、`can_add` と `can_exchange` は $O(1)$、`circuit` は道の長さ $O(|I|)$、`add` は Union-Find の $O(\alpha)$ です。

## 中身

`build` で森を根付き木にし、深さ、親への辺、オイラー順の入りと出を持ちます。`can_exchange(y, x)` は、y の下側の頂点の部分木に x の両端のちょうど一方が入るかを $O(1)$ で見ます。`circuit(x)` は、x の両端から深いほうを親へたどります。

`add` は成分の根の上の Union-Find で連結を覚え、`can_add` はそれを見ます。
