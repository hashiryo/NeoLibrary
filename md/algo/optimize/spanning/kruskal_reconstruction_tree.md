---
title: Kruskal の再構成木
documentation_of: ../../neo/algo/optimize/spanning/kruskal_reconstruction_tree.hpp
---

無向グラフの辺を重みの順に併合した履歴を木にします。2 頂点が初めて同じ成分に入る重みや、しきい値の重みまで辺を加えたときの成分を引けます。

```cpp
enum class KruskalOrder { increasing, decreasing };

struct SpanningTreeEdge {
  int from, to;
  std::int64_t weight;
};

class KruskalReconstructionTree {
 public:
  struct Node {
    int parent = -1;
    int left = -1;
    int right = -1;
    int vertex_count = 1;
    std::optional<std::int64_t> weight;
  };
  KruskalReconstructionTree(int n, std::span<const SpanningTreeEdge> edges,
                            KruskalOrder order = KruskalOrder::increasing);
  int size() const noexcept;
  int node_count() const noexcept;
  const Node& node(int index) const;
  int merge_node(int u, int v) const;                            // O(1)
  std::optional<std::int64_t> merge_weight(int u, int v) const;  // O(1)
  int component_at(int v, std::int64_t threshold) const;         // O(log^2 (n + 1))
};
```

頂点は `0` から `n - 1` の番号です。`edges` は `SpanningTreeEdge{from, to, weight}` の並びで、非連結のグラフや多重辺も受けます。

葉は `0` から `n - 1` で、辺を 1 本併合するたびに `n` から新しい番号の節を作ります。根の親と葉の子は `-1`、葉の `weight` は `std::nullopt` です。`merge_node(u, v)` は 2 頂点が初めて同じ成分に入る節で、`u == v` なら `u`、非連結なら `-1` を返します。`merge_weight(u, v)` はそのときの辺の重みです (`u == v` か非連結なら `std::nullopt`)。`component_at(v, threshold)` は、しきい値の重みまで辺を加えたときの、`v` を含む成分を表す節を返します (`increasing` なら重みが `threshold` 以下の辺、`decreasing` なら `threshold` 以上の辺を加えます)。

`order` は `KruskalOrder::increasing` (軽い辺から。既定) か `KruskalOrder::decreasing` (重い辺から) で、同じ重みの辺は入力の順に処理します。`increasing` なら `merge_weight` は 2 頂点を繋ぐ経路の辺の最大値の最小 (最大ボトルネック)、`decreasing` なら辺の最小値の最大です。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Graph/Kruskal_Reconstruction_Tree.cpp` (CC0-1.0) の写しです。同梱の最小全域森も含めて名前空間 `spanning_tree_internal` に閉じ、外には `KruskalOrder`、`KruskalReconstructionTree`、`SpanningTreeEdge` を `using` で出しました。同梱の LCA と UnionFind は公開の `LCA` (と `Tree`) と `UnionFind` に替え、`component_at` の深さと k 個上の祖先は公開の `Tree` から引きます。最小全域森の写しは `mst_sensitivity.hpp` と同じマクロで共有するので残しています。入力の検査は `NDEBUG` のときに省きます。中のコメントと書式は元のままです。

AtCoder ABC394 G で、24 ケースの最大が手元 (M2、pj run --env local) で 110 ms、替える前の写し (old-neo) が 131 ms でした (入力と出力を含む値)。
