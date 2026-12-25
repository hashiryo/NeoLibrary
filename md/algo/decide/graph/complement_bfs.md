---
title: 補グラフの BFS と連結成分
documentation_of: ../../neo/algo/decide/graph/complement_bfs.hpp
---

無向グラフの補グラフを幅優先探索し、連結成分と始点からの距離を求めます。

```cpp
std::vector<int> complement_graph_components(const CSR<int>& adj);
template <EdgeRange Es> std::vector<int> complement_graph_components(int n, const Es& es);
std::vector<int> complement_bfs(const CSR<int>& adj, const std::vector<int>& sources);
template <EdgeRange Es> std::vector<int> complement_bfs(int n, const Es& es, const std::vector<int>& sources);
```

`adj` は元のグラフの無向隣接で、`adjacency_vertex(n, es, Dir::both)` の結果です ([adjacency](../../../base/core/graph/adjacency.md))。辺の並び `es` を受ける版は、その中で隣接を組んでから呼びます。計測区間の外で隣接を組んでおきたいときは、`adj` を受ける版を呼びます。元のグラフの辺は単純でなくてもかまいません。多重辺は隣接の有無だけを見るので無視され、自己ループは補グラフの辺になりません。

`complement_graph_components` は、頂点ごとの成分の番号を返します。成分の番号は 0 から、その成分の最小の頂点の順に振ります。`complement_bfs` は、`sources` の各頂点から補グラフでの最短距離を返します。届かない頂点は -1 です。`sources` は重複してよく、空ならすべての頂点が -1 になります。どちらも $O(N + M)$ です。$N$ は頂点の数、$M$ は元のグラフの辺の数です。

procon-judge の yosupo-connected-components-of-complement-graph ($N, M \le 5 \times 10^5$) で、この関数を使う提出を比べています。

## 中身

補グラフの辺を全部作ると $O(N^2)$ になります。未訪問の頂点を双方向リストに持ち、幅優先探索の各頂点 $u$ で元のグラフの隣に印を付けてから、リストを 1 回なめます。印の付いていない頂点は補グラフで $u$ の隣なので、リストから外して待ち行列に入れます。頂点をリストから外すのは $N$ 回だけで、飛ばすのは、印の付いた頂点と、すでに外した頂点をなめる分です。印は $u$ ごとに付け直すので、なめる回数は頂点ごとに 1 回で、飛ばす回数は元の辺の本数の 2 倍までです。よって合わせて $O(N + M)$ になります。

`complement_graph_components` は、待ち行列が空になったら、残っている最小の頂点から探索をやり直します。`complement_bfs` は、始点をすべて待ち行列に入れて探索し、届かない頂点は -1 のままにします。
