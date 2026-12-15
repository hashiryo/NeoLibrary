---
title: トポロジカルソート
documentation_of: ../../neo/algo/decide/graph/topological_sort.hpp
---

有向グラフの頂点を、どの辺 $(u, v)$ でも $u$ が $v$ より前に来るように並べます。

```cpp
template <EdgeRange Es> std::optional<std::vector<int>> topological_sort(int n, const Es& edges);
template <EdgeRange Es> std::optional<std::vector<int>> topological_sort_min(int n, const Es& edges);
```

頂点は 0 から $n - 1$ の番号で、`edges` は有向辺 $(u, v)$ の列 ($u \to v$) です。要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../../base/core/graph/EdgeRange.md) で、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。自己ループは閉路で、多重辺は本数だけ入次数を増やします。閉路があれば `nullopt` を返します。

- `topological_sort`: 入次数 0 の頂点を積んで取り出すだけの並びを返します。同じ入力でも並びは 1 つに決まりません。$O(N + M)$。
- `topological_sort_min`: 入次数 0 の頂点を番号の小さいものから取り出すので、辞書順で最小の並びを返します。$O((N + M) \log N)$。

```cpp
std::vector<std::pair<int, int>> edges = {{0, 1}, {1, 2}, {3, 1}};
auto order = topological_sort_min(4, edges);  // {0, 3, 1, 2}
```

閉路の判定だけが要るときは、`strongly_connected_components` の成分の数が頂点の数に等しいかで分かります。

## 中身

辺の列を 1 回なめて、行き先の CSR と入次数を作ります。入次数 0 の頂点を積 (または最小の頂点を取り出す優先度付きキュー) に入れ、1 つ取り出してはその行き先の入次数を 1 減らし、0 になったら入れる、を繰り返します。取り出した頂点の数が $n$ に満たなければ、閉路が残っているので `nullopt` です。

300 seed の乱択 (頂点の乱択の並びに辺の向きを合わせた DAG、多重辺と孤立点を含む) で、返した並びが頂点の順列でどの辺も前後関係を満たすことを確かめ、$n \le 7$ では順列の全列挙で作った辞書順最小の並びと一致することを確かめています。自己ループ、2 頂点の往復、100 頂点の閉路では `nullopt` を返します。
