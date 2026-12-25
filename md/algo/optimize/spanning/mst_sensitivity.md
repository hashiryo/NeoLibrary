---
title: 最小全域木の感度 (交換する辺)
documentation_of: ../../neo/algo/optimize/spanning/mst_sensitivity.hpp
---

無向グラフの各辺を 1 本だけ除いたとき、または強制したときの最小全域森の辺と、交換する辺を求めます。

```cpp
struct SpanningTreeEdge {
  int from, to;
  std::int64_t weight;
};

struct SpanningForestSensitivity {
  std::vector<std::size_t> forest;                      // 選んだ森の辺の番号
  std::vector<std::optional<std::size_t>> exchange;      // 辺ごとの交換する辺の番号
};

SpanningForestSensitivity minimum_spanning_forest_sensitivity(
    int n, std::span<const SpanningTreeEdge> edges);
std::vector<std::size_t> minimum_spanning_forest(
    int n, std::span<const SpanningTreeEdge> edges);     // 選んだ森の辺の番号だけ
```

頂点は `0` から `n - 1` の番号です。`edges` は `SpanningTreeEdge{from, to, weight}` の並びで、非連結・多重辺・負の重みも受けます。重みの総和は計算しません。

`exchange[i]` は、辺 `i` が森に含まれるときは、`i` を除いて代わりに入れる最小の重みの非木辺です (代わりが無ければ `std::nullopt`)。辺 `i` が森に含まれないときは、`i` を強制するとき除く木辺です (自己辺は `std::nullopt`)。同じ重みの候補は入力の番号が小さいものを選びます。時間は $O(n \log(n + 1) + m(\log(m + 1) + \log(n + 1)))$、領域は $O(n \log(n + 1) + m)$ です。

`minimum_spanning_forest` は、重みの順に辺を Kruskal で選んだ森の辺の番号を返します。辺が 1024 本以上のときは重みを基数ソートで並べ、それより少ないときは比較の並べ替えで並べます。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Graph/MST_Sensitivity.cpp` (CC0-1.0) の写しです。同梱の最小全域森も含めて名前空間 `spanning_tree_internal` に閉じ、外には `minimum_spanning_forest`、`minimum_spanning_forest_sensitivity`、`SpanningForestSensitivity`、`SpanningTreeEdge` を `using` で出しました。二重読み込みの防ぎのマクロに `NEO_SPANNING_` を付け直し、入力の検査は `NDEBUG` のときに省きます。中のコメントと書式は元のままです。`KruskalReconstructionTree` のヘッダ (kruskal_reconstruction_tree.hpp) と同じ名前空間と防ぎのマクロを使っているので、どちらを先に読んでも組み合わせて使えます。

PAST202004 O で、26 ケースの最大が手元 (M2、pj run --env local) で 85 ms、写しが 67 ms でした (入力と出力を含む値)。
