---
title: グラフの頂点の部分集合ごとの数え上げ (基本量)
documentation_of: ../../neo/algo/count/graph/graph_basic.hpp
---

頂点 $n$ 個の無向グラフ (多重辺と自己ループも可) について、頂点の部分集合 $S$ ごとに基本量を数えます。返す列の $S$ 番目は、$S$ が誘導する部分グラフ (の辺の部分集合) についての値です。辺の列は、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../../base/core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。

```cpp
sps::Edges es = {{0, 1}, {1, 2}};
auto e = sps::edge_num(n, es);                 // 頂点の集合の中の辺の数 (自己ループは数えない)
auto c = sps::connected_component_num(n, es);  // 連結成分の数
```

| 関数 | 返すもの |
| --- | --- |
| `edge_num(n, es)` | 頂点の集合の中の辺の数 (自己ループは数えない) |
| `connected_component_num(n, es)` | 連結成分の数 |
| `cycle_space_rank(n, es)` | 閉路空間の次元 (自己ループは数えない) |
| `odd_deg_num(n, es)` | 次数が奇数の頂点の数 |
| `selfloop_num(n, es)` | 自己ループの数 |

集合冪級数の演算を使う数え上げ (`graph<T>`、`connected_graph<T>`、`tree<T>` など) は [graph](graph.md) にあり、こちらはその共通部 (ranked_xor などの核) を読みません。`edge_num` だけは部分集合のゼータ変換 (`sps::subset_zeta`) を使います。5 つだけを使う提出は、このヘッダを直に include してください。

[graph.hpp](graph.md) はこのヘッダを読むので、graph.hpp を include している提出は include を変えずにこれらの関数を使えます。
