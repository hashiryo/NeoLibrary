---
title: k 番目までの s-t 単純路 (Yen の方法)
documentation_of: ../../neo/algo/compute/graph/k_shortest_simple_paths.hpp
---

重みの非負なグラフで、s から t への単純路 (同じ頂点を通らない路) を、長さの小さい順に k 本まで返します。

```cpp
struct ShortestPathEdge {
  int from, to;
  std::uint64_t weight;
};
struct SimpleWeightedPath {
  std::uint64_t distance;
  std::vector<int> vertices;
  std::vector<std::size_t> edges;
};
std::vector<SimpleWeightedPath> k_shortest_simple_paths(
    int n, std::span<const ShortestPathEdge> edges, int source, int target,
    std::size_t k, bool undirected = false);
```

頂点は `0` から `n - 1` の番号です。`edges` は `ShortestPathEdge{from, to, weight}` の並びで、自己辺と多重辺があってかまいません。`undirected` が `true` なら無向辺として両向きに通します。

返す路は `distance` (重みの和)、`vertices` (頂点の列)、`edges` (入力の順の辺の番号の列) を持ちます。長さが同じでも、辺の番号の列が違う単純路は別に数えます。同じ長さどうしの順は決めません。始点と終点が同じなら、長さ 0 の路だけを返します。重みの和が `uint64_t` を超える路は返しません。路が `k` 本に足りなければ、あるだけ返します。`k == 0` なら空を返します。`NDEBUG` でないときの範囲外の端点は例外で止まります。

## 例

4 頂点の正方形に、中心の頂点 0 から 1、2、3、4 へ辺を引いたグラフです。頂点 2 から 4 への単純路を 3 本取ります。

```cpp
std::vector<ShortestPathEdge> edges = {
  {0, 1, 2}, {0, 2, 2}, {0, 3, 2}, {0, 4, 2},
  {1, 2, 3}, {2, 3, 3}, {3, 4, 3}, {4, 1, 3},
};
auto paths = k_shortest_simple_paths(5, edges, 1, 3, 3, true);
// paths[0].distance == 4  (1 -> 0 -> 3)
// paths[1].distance == 6  (1 -> 2 -> 3 など)
```

## 仕組み

Yen の方法です。最短の単純路を 1 本求めたあと、採用済みの路の各接頭辞について、そこから先の辺を塞いで最短路をもう 1 回求め、候補の組に入れます。候補のうち短いものを 1 本採用して、`k` 本になるか候補が尽きるまで繰り返します。最短路は Dijkstra で求めます。最悪の手間は $O(k n (n + m \log(m + 1) + n \log(k + 1) + k))$、領域は $O(n + m + k n)$ です。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Graph/K_Shortest_Simple_Paths.cpp` (CC0-1.0) の写しです。名前空間 `sirkit` を `k_shortest_simple_paths_internal` に改名し、外には `k_shortest_simple_paths`、`ShortestPathEdge`、`SimpleWeightedPath` を `using` で出しました。二重読み込みの防ぎのマクロに `NEO_YEN_` を付け直し、入力の検査は `NDEBUG` のときに省きます。中のコメントと書式は元のままです。

yukicoder 1069 で使います。手元 (M2、`pj run --env local`、81 ケース) の最大は、この関数を使う提出が 155 ms、写しが 165 ms でした (入力と出力を含む値)。
