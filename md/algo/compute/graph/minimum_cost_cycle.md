---
title: 最小費用閉路 (重みつき有向・無向)
documentation_of: ../../neo/algo/compute/graph/minimum_cost_cycle.hpp
---

重みつきのグラフの、辺の重みの和がいちばん小さい閉路を求めます。自己ループ (長さ 1) も閉路とみなします。

```cpp
template <class T> struct MinimumCostCycle {
  T weight;                 // 閉路の辺の重みの和
  std::vector<int> vertex;  // 閉路の頂点の列。vertex[0] == vertex.back() で、長さは辺の数 + 1
  std::vector<int> edge;    // 閉路の辺の番号。edge[i] は vertex[i] から vertex[i + 1] へ進む辺
};
template <EdgeRange Es, class Ws>
std::optional<MinimumCostCycle<std::ranges::range_value_t<Ws>>>
minimum_cost_cycle_directed(int n, const Es& es, const Ws& w);
template <EdgeRange Es, class Ws>
std::optional<MinimumCostCycle<std::ranges::range_value_t<Ws>>>
minimum_cost_cycle_undirected(int n, const Es& es, const Ws& w);
```

有向では辺 i は `es[i]` の `[0]` から `[1]` へ向かう辺です。無向では同じ辺を往復する閉路を数えません。閉路が無ければ `std::nullopt` を返します。

辺の列は [EdgeRange](../../../base/core/graph/EdgeRange.md) なら何でもよく、`w` は辺の番号で引く重みの並びです。重みは 0 以上で、閉路の重みの和が `w` の要素の型に収まること。頂点は 0 から n - 1 の番号です。平行な辺と自己ループがあってかまいません。無向で平行な辺が 2 本あれば、その 2 本を使う閉路 (長さ 2) も閉路です。

時間は O(n * (m log n))、記憶は O(n + m) です。

```cpp
std::vector<std::array<int, 2>> es = {{0, 1}, {1, 2}, {2, 0}, {0, 2}};
std::vector<long long> w = {1, 2, 4, 9};
auto r = minimum_cost_cycle_undirected(3, es, w);
// r->weight = 7 (0 -> 1 -> 2 -> 0)、r->vertex = {0, 1, 2, 0}、r->edge = {0, 1, 2}
```

## 中身

どちらも、閉路の番号がいちばん小さい頂点を r として 1 回ずつ Dijkstra を回します。

有向では、r より小さい頂点へ入る辺を使わない縛りで r から Dijkstra します。r へ戻る道の長さが、r をいちばん小さい頂点とする閉路の最小になります。r から出る辺で Dijkstra を始め、r へ緩めたらその時点で打ち切ります。

無向では、r から Dijkstra して最短路の木を作り、木の辺でない辺 (a, b) を 1 本足します。r から a と r から b への木の道と合わせると閉路になります。2 つの道が共有する先頭は、いちばん深い共通の頂点で切ります。重みが 0 の辺があると、切る前の道が閉路にならないことがあるためです。

重みが 0 以上なので、閉路を 1 周するより短い閉じた歩行は、中の短い閉路に置き換えられます。Dijkstra の木の道と 1 本の辺で作る閉じた歩行の最小が、そのまま閉路の最小になります。

procon-judge の yuki-1320 (Two Type Min Cost Cycle、N <= 2000、M <= 2000、重みは 10^9 以下) は、この部品を使う提出が公式の 62 ケースで手元 (Apple M2 Max) の AC でした。algo 時間の合計は 218.3 ms で、全頂点から Dijkstra を回す手書きの実装 (1319.6 ms) の 0.17 倍です。小さい多重グラフ (自己ループと平行な辺を含む) で全部の閉路を列挙する愚直解と、少し大きいグラフで Floyd–Warshall と辺を 1 本ずつ除く Dijkstra の愚直解に、ASan と UBSan の下でも一致しました。
