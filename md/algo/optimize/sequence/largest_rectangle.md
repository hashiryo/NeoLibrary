---
title: ヒストグラムと格子の最大長方形
documentation_of: ../../neo/algo/optimize/sequence/largest_rectangle.hpp
---

ヒストグラムに内接する最大の長方形と、条件を満たすマスだけからなる格子の最大の長方形を、単調なスタックで線形時間で求めます。

```cpp
struct HistogramRectangle { std::size_t left, right; std::uint64_t height, area; };
struct GridRectangle { std::size_t top, bottom, left, right; std::uint64_t area; };
template <class Heights> HistogramRectangle largest_histogram_rectangle(const Heights& heights);  // 幅 1 の棒の並び (0 以上の整数の列)
template <class Accepted>
GridRectangle largest_grid_rectangle(std::size_t rows, std::size_t cols, Accepted&& accepted);  // accepted(row, col) が真のマスだけ
```

座標は 0 始まりの半開区間です。`largest_grid_rectangle` は `accepted(row, col)` を行優先で各マス 1 回ずつ呼ぶので、マスを読みながら渡せます。面積が 0 なら全部の項目が 0 です。最大の面積が `std::uint64_t` を超えるときは `std::overflow_error` を投げます。ヒストグラムは $O(n)$ 時間と $O(n)$ の領域、格子は $O(HW)$ 時間と $O(W)$ の領域です。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Algorithm/Largest_Rectangle.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `largest_rectangle_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

AOJ DPL_3_B では、手元 (M2) で、行ごとに [CartesianTree](../../../base/ds/tree/CartesianTree.md) で区間を求めた提出の 25 ms に対して 40 ms で、速さの得はありませんでした。最大長方形を 1 つの関数で求められる道具として置いています。
