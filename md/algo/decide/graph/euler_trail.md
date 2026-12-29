---
title: Euler 路 (オイラー路)
documentation_of: ../../neo/algo/decide/graph/euler_trail.hpp
---

すべての辺をちょうど 1 回ずつ通る歩行 (Euler 路) を 1 つ求めます。始点と終点は違ってもよく、閉路でもかまいません。

```cpp
struct EulerTrail {
  std::vector<int> vertex;  // 長さ m + 1。vertex[i] から vertex[i + 1] へ辺 edge[i] で進む
  std::vector<int> edge;    // 長さ m。辺の番号
};
template <EdgeRange Es> std::optional<EulerTrail> euler_trail_directed(int n, const Es& es);
template <EdgeRange Es> std::optional<EulerTrail> euler_trail_undirected(int n, const Es& es);
```

有向グラフは `euler_trail_directed` に、無向グラフは `euler_trail_undirected` に渡します。頂点は 0 から n - 1 の番号で、`es` の要素は構造化束縛で 2 つの端点に分けられる型なら何でもかまいません ([EdgeRange](../../../base/core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。有向では辺 i は `es[i]` の `[0]` から `[1]` へ向かう辺です。多重辺と自己ループがあってよいです。

Euler 路があれば `{頂点の列 (長さ m + 1), 辺の番号の列 (長さ m)}` を返し、無ければ `std::nullopt` を返します。$n \ge 1$ が要ります。辺の無いグラフでは `{0}` と空の列を返します。

```cpp
std::vector<std::array<int, 2>> es = {{0, 1}, {1, 2}, {2, 0}};
if (auto trail = euler_trail_directed(3, es)) {
  // trail->vertex = {0, 1, 2, 0}, trail->edge = {0, 1, 2}
}
```

## 中身

判定は次の 2 つです。有向では、(出次数 − 入次数) が +1 の頂点が高々 1 つ、−1 の頂点が高々 1 つ、ほかは 0 であること。無向では、奇数の次数の頂点が 0 個か 2 個であること。連結かどうかは別に調べません。次数の条件が合っていれば、始点から届かない辺があるときに限り、次の構成で使う辺が $m$ 本より少なくなるからです。

構成は Hierholzer の方法です。始点から行きがけに辺を 1 本ずつ使い、行き止まりから戻りながら頂点を後ろから書きます。有向では次数の差から始点を、無向では奇数次数の頂点を始点にします (どちらも無ければ、辺のある頂点をどれでも)。頂点と辺の数の和に比例する時間で求めます。
