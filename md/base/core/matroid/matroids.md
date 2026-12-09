---
title: マトロイドの型
documentation_of: ../../../neo/base/core/matroid/matroids.hpp
---

[マトロイドの交差](../../../algo/optimize/matroid/matroid_intersection.md) と [マトロイドの和](../../../algo/optimize/matroid/matroid_union.md) に渡すマトロイドの型です。どの型も、要素を $0, 1, \dots$ の番号で表します。5 つの型はそれぞれ別のヘッダにあり、このヘッダはそれを読む束ねだけです。

```cpp
template <EdgeRange Es>
GraphicMatroid(int n, const Es& edges);
PartitionMatroid(const std::vector<int>& part, const std::vector<int>& cap);
XorMatroid(const std::vector<unsigned long long>& v);
template <EdgeRange Es>
TransversalMatroid(int l, int r, const Es& edges);
template <EdgeRange Es>
CographicMatroid(int n, const Es& edges);
```

グラフを受ける 3 つの型 (GraphicMatroid、TransversalMatroid、CographicMatroid) の辺の列は、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。

| 型 | 要素 | 独立な集合 | 持つ操作 |
| --- | --- | --- | --- |
| [GraphicMatroid](./GraphicMatroid.md) | n 頂点のグラフの辺 | 閉路を含まない (森) | can_exchange、circuit、add、erase |
| [PartitionMatroid](./PartitionMatroid.md) | 組 part[x] に属する要素 (-1 なら制限なし) | 組 c の要素が cap[c] 個以下 | can_exchange、circuit、add、erase |
| [XorMatroid](./XorMatroid.md) | 64 bit のベクトル | xor で線形独立 | can_exchange、circuit、add |
| [TransversalMatroid](./TransversalMatroid.md) | 二部グラフの左の頂点 | マッチングで覆える | circuit |
| [CographicMatroid](./CographicMatroid.md) | n 頂点のグラフの辺 | 取り除いても連結成分の数が変わらない | can_exchange |

どの型も `size()`、`build(I)`、`can_add(x)` を持ちます。型がどの操作を持つかの判定は [concepts](./concepts.md) にあり、算法はそれを見て、持っている操作だけを使う道を選びます。GraphicMatroid、PartitionMatroid、XorMatroid の `add(x)` は、独立と分かっている要素を中の構造を作り直さずに足す口です。交差と和が、そのまま入る要素ごとの `build` を省くために使います。

GraphicMatroid と PartitionMatroid は `erase(x)` も持ち、`add` と `erase` のどちらのあとも `can_add`、`can_exchange`、`circuit` がそのまま正しいです (`Updatable`)。交差と和は、両方の型が `Updatable` のとき、増加路や入れ替えのたびの `build` も省きます。XorMatroid の `add` は `can_add` だけを保ち (次の `build` まで `can_exchange` と `circuit` は使えません)、`erase` は持ちません。

辺は多重辺と自己ループがあってもかまいません。TransversalMatroid の辺は {左の頂点, 右の頂点} です。
