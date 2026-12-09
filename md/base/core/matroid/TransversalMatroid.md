---
title: 横断マトロイド
documentation_of: ../../../neo/base/core/matroid/TransversalMatroid.hpp
---

左の頂点 $l$ 個、右の頂点 $r$ 個の二部グラフで、左の頂点の集合のうちマッチングで覆えるものを独立とするマトロイドです。要素は左の頂点です。

```cpp
template <EdgeRange Es>
TransversalMatroid(int l, int r, const Es& edges);
```

辺の列は、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../core/graph/EdgeRange.md) で、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。辺は {左の頂点, 右の頂点} です。`can_add` は x の次数、`circuit` は交互路の探索 $O(E)$ です。`build` は前のマッチングを残して覆い直すので、最悪 $O(r E)$ です。

## 中身

`build` は前のマッチングのうち I に残る組を残し、I の空いた頂点から増加路を探して覆い直します。そのあと、空いた右の頂点から交互路を逆にたどり、空いた右の頂点へ届く右の頂点 (good) に印を付けます。`can_add(x)` は x の隣に good があるかで、`circuit(x)` は x から交互路を幅優先でたどり、届いた右の頂点の相手 (I の要素) を列挙します。
