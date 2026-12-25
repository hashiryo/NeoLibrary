---
title: 奇数長の閉路を 1 つ見つける
documentation_of: ../../neo/algo/decide/graph/find_odd_cycle.hpp
---

無向グラフの奇数長の閉路を 1 つ、頂点の列と辺の番号の列で返します。奇数長の閉路が無ければ `nullopt` です。

```cpp
template <EdgeRange Es> std::optional<Cycle> find_odd_cycle(int n, const Es& es);
```

返す `Cycle` は [find_cycle](find_cycle.md) と同じ形です。`vertex` と `edge` は同じ長さ $k$ で、$k$ は奇数です。`vertex[i]` から `vertex[(i + 1) % k]` へ辺 `edge[i]` で進みます。頂点はどれも 1 回だけ現れます。

- 自己ループは長さ 1 の閉路として返します。
- 同じ 2 頂点を結ぶ辺が 2 本あっても、その 2 本が作る閉路は長さ 2 の偶数なので、奇数長の閉路にはしません。別の奇数長の閉路があればそちらを返します。
- 多重辺と自己ループがあってよいです。頂点は 0 から $n - 1$ の番号で、`es` は辺の列です ([EdgeRange](../../../base/core/graph/EdgeRange.md))。$O(N + M)$。

```cpp
std::vector<std::pair<int, int>> es = {{0, 1}, {1, 2}, {2, 0}};
auto c = find_odd_cycle(3, es);  // vertex = {0, 1, 2}, edge = {0, 1, 2}
```

二部グラフかどうかだけを知りたいときは [bipartite_coloring](bipartite_coloring.md) を使います。AtCoder ABC472 E (Odd Cycle) のように、奇数長の閉路そのものを出力させる問題で使います。

## 中身

幅優先探索で、根からの深さの偶奇で 2 色に塗ります。辺の両端の色が同じになったら、その辺 (木に含まれない辺) と幅優先木の道を合わせます。木の道の長さは、深さの偶奇が同じ 2 頂点の間なので偶数です。辺を 1 本足すと奇数長の閉路になり、木の道の頂点は相異なるので、そのまま単純な閉路です。最後に見つかった辺の 2 頂点から、親をたどって最小共通祖先まで上がり、道の頂点と辺の番号を並べます。

実装は自分で書きました。参考にした公開の実装は maspy の find_odd_cycle で、コードは写していません。maspy の実装は有向グラフも受けるために強連結成分に分けて 2 倍の頂点のグラフの幅優先探索を使いますが、ここでは無向だけを受けるので、深さの偶奇の塗り分けだけで求めます。

乱択で [bipartite_coloring](bipartite_coloring.md) と突き合わせました。頂点 1 から 12 個、辺 0 から 24 本のグラフ 5000 個 (自己ループと多重辺を含む) で、奇数長の閉路があるかどうかが一致し、返した頂点と辺の列が長さ奇数の単純な閉路になっていることを確かめました。
