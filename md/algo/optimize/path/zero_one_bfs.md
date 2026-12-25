---
title: 0-1 BFS (重みが 0 か 1 の最短路)
documentation_of: ../../neo/algo/optimize/path/zero_one_bfs.hpp
---

重みが 0 か 1 の有向グラフで、1 つの始点からの最短距離と前の頂点を求めます。

```cpp
template <class Neighbors>
ZeroOnePaths zero_one_bfs(int n, int source, Neighbors&& neighbors);

struct ZeroOnePaths {
  std::vector<int> distance;  // 最短距離。到達できない頂点は -1
  std::vector<int> parent;    // 前の頂点。始点は始点自身、到達できない頂点は -1
};
```

頂点は `0` から `n - 1` の番号です。`neighbors(vertex, visit)` は `vertex` から出る辺ごとに `visit(to, weight)` を呼びます。`weight` は 0 か 1 です。`visit` は呼び出しの中で辺の処理を終えてください。1 頂点ぶんの辺を次数に比例する時間で引けるなら、時間と領域は $O(n + m)$ です。`n < 0` と、`NDEBUG` でないときの範囲外の頂点は例外で止まります。

両端キューを使い、重み 0 の辺で緩和した頂点は前に、重み 1 の辺で緩和した頂点は後ろに積みます。同じ頂点は、もっと小さい距離が見つかるたびに積み直します。

## 例

4 × 4 の迷路で、隣の道へ歩く辺を重み 0、5 × 5 の範囲の道へ移る辺を重み 1 にして渡します。

```cpp
std::vector<std::string> grid = {"..#.", "..#.", ".#..", ".#.."};
int h = 4, w = 4;
auto result = zero_one_bfs(h * w, 0, [&](int v, auto visit) {
  int y = v / w, x = v % w;
  for (int dy = -2; dy <= 2; ++dy)
    for (int dx = -2; dx <= 2; ++dx) {
      int ny = y + dy, nx = x + dx;
      if (0 <= ny && ny < h && 0 <= nx && nx < w && grid[ny][nx] == '.')
        visit(ny * w + nx, std::abs(dy) + std::abs(dx) == 1 ? 0 : 1);
    }
});
// result.distance[15] == 1
```

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Graph/Zero_One_BFS.cpp` (CC0-1.0) の写しです。名前空間を外し、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

AtCoder ABC176 D で、この関数を使う提出が手元 (M2、25 ケースの最大) で 138 ms、写しが 209 ms でした。
