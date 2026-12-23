---
title: 閉路を 1 つ見つける
documentation_of: ../../neo/algo/decide/graph/find_cycle.hpp
---

グラフの閉路を 1 つ、頂点の列と辺の番号の列で返します。閉路が無ければ `nullopt` です。

```cpp
struct Cycle {
  std::vector<int> vertex;
  std::vector<int> edge;
};
template <EdgeRange Es> std::optional<Cycle> find_cycle_directed(int n, const Es& es);
template <EdgeRange Es> std::optional<Cycle> find_cycle_undirected(int n, const Es& es);
```

`vertex` と `edge` は同じ長さ $k$ で、`vertex[i]` から `vertex[(i + 1) % k]` へ辺 `edge[i]` で進みます。頂点はどれも 1 回だけ現れます。

- 有向では、辺 $i$ は `es[i]` の 1 つ目の頂点から 2 つ目の頂点へ向かいます。
- 無向では、1 本の辺を行って戻るだけのものは閉路にしません。同じ 2 頂点を結ぶ辺が 2 本あれば、長さ 2 の閉路です。
- 自己ループは長さ 1 の閉路です。

頂点は 0 から $n - 1$ の番号で、`es` は辺の列です ([EdgeRange](../../../base/core/graph/EdgeRange.md))。$O(N + M)$。

有向は深さ優先でたどります。無向は隣接を作らず、次数 1 の葉を順に削ってから残りを歩くので、有向より速くなります。

```cpp
std::vector<std::pair<int, int>> es = {{0, 1}, {1, 2}, {2, 1}, {2, 0}};
auto c = find_cycle_directed(3, es);  // vertex = {1, 2}, edge = {1, 2}
```

閉路があるかどうかだけを知りたいときは、有向なら [topological_sort](topological_sort.md) が `nullopt` を返すかで分かります。

## 中身

隣接を CSR で組み、深さ優先でたどります。いま道の上にある頂点へ戻る辺を見つけたら、道のうちその頂点から先と、戻る辺を返して打ち切ります。閉路がすぐ見つかるグラフでは、時間のほとんどが隣接を組む分です。

無向では、来た辺だけを辺の番号で除きます。親の頂点で除くと、2 頂点を結ぶ 2 本の辺の閉路を落とすからです。

乱択の有向グラフと無向グラフ 300000 個 (閉路の無いグラフ、自己ループ、多重辺を含む) で、閉路の有無が `topological_sort` や Union-Find で調べた結果と一致することと、返した列が閉路になっていることを確かめています。
