---
title: 最小 Steiner 木
documentation_of: ../../neo/algo/optimize/spanning/minimum_steiner_tree.hpp
---

連結な無向グラフと結ぶべき頂点の集合 X について、X のどの 2 頂点も連結にする部分グラフのうち、辺の重みの和が最小のものを求めます。

```cpp
template <EdgeRange Es, class Ws>
std::pair<std::ranges::range_value_t<Ws>, std::vector<int>>
minimum_steiner_tree(int n, const Es& es, const Ws& w, const std::vector<int>& terminals);
```

頂点 n 個のグラフを、辺の並び `es` と、辺の番号で引く重みの並び `w` で渡し、結ぶべき頂点を `terminals` に並べます (`w[i]` が辺 i の重み)。`es` の要素は構造化束縛で 2 つの端点に分けられる型なら何でもかまいません ([EdgeRange](../../../base/core/graph/EdgeRange.md))。多重辺、自己ループ (使いません)、重み 0 の辺があってよいです。重みは 0 以上で、総和が `w` の要素の型に収まる必要があります。`terminals` の頂点は重複しないことが前提です。

返すのは `{重みの和, 選んだ辺の番号の並び}` です。`terminals` が 1 個以下なら `{0, {}}` を返します。

## 仕組み

Dreyfus-Wagner のビット DP です。`dp[S][v]` を「terminal の集合 S を v で結ぶ部分木の最小重み」とします。

1. S が 1 個の terminal t なら `dp[{t}][t] = 0`、ほかは INF。
2. S を空でない 2 つの A と S \ A に分け、同じ v で併せた `dp[A][v] + dp[S \ A][v]` で `dp[S][v]` を下げます。最小のビットを A の側に固定して、同じ分け方を 2 回見ません。
3. そのあと、辺をたどって v を動かす緩め (多始点の最短路) を 1 回行います。

`n` が 128 以下なら、最初に Floyd-Warshall で全頂点間の距離を一度だけ求め、3 を `d[v] = min_u (d[u] + dist[u][v])` にします。分岐の無い繰り返しになり、ベクトル化が効きます。それより大きい `n` では Dijkstra にします。

計算の間は親を覚えません。復元では、たどる集合 (多くて 2K 個) だけ、2 と 3 を親を覚えながら Dijkstra で計算し直します。重み 0 の辺があっても、Dijkstra の親は輪になりません。

K を terminal の数として、状態が $2^K n$ 個、分割の列挙が全体で $3^K$ 通りです。全体で $O(3^K n + 2^K \min(n^2, (m + n) \log n))$ です。手元 (M2) で、$n = 100$、$m = 1000$、$K = 12$ が 40 ms ほどでした (2026-12-23)。前は、緩めを $O(n^2)$ の Dijkstra にしていて 130 ms ほどかかっていました。
