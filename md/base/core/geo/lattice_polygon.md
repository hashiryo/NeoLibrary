---
title: 格子多角形の格子点の数 (Pick の定理)
documentation_of: ../../neo/base/core/geo/lattice_polygon.hpp
---

整数の頂点からなる多角形の内部と境界にある格子点の数を、Pick の定理で求めます。

```cpp
struct LatticePolygonPoints {
  std::uint64_t interior;
  std::uint64_t boundary;
  std::uint64_t total() const;   // interior + boundary
};

LatticePolygonPoints lattice_polygon_points(
    std::span<const std::pair<std::int64_t, std::int64_t>> vertices);
```

`vertices` は多角形の頂点を境界順 (時計回り・反時計回り、閉路の先頭の再掲も可) に並べたものです。`vector<Point<long long>>` や `vector<std::array<long long, 2>>` のように、要素を 2 つの整数に分けられる列なら、ほかの型でも渡せます。返すのは内部の格子点の数 `interior`、境界の格子点の数 `boundary`、その和 `total()` です。

各軸の最大の座標差が $2^{32} - 1$ を超えるときと、`interior` と `boundary` の和が `std::uint64_t` を超えるときは `std::overflow_error` になります。空、1 点、一直線上の入力にも対応し、1 点と一直線上の入力の `interior` は 0 です。頂点数 $n$、最大の座標差を $w$ として $O(n \log(w + 2))$ 時間、$O(1)$ の追加領域です。整数だけで正確に計算します。

面積の 2 倍は辺の外積の和で求め、境界の点の数は辺ごとの $\gcd(|dx|, |dy|)$ の和です。座標を真ん中に寄せて 64 bit の範囲で計算し、面積の和だけ 128 bit で持ちます。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Geometry/Lattice_Polygon.cpp` (CC0-1.0) の写しです。名前空間 `sirkit` と `detail` を外し、内部の補助を名前空間 `lattice_polygon_internal` にしました。同梱の幾何の型と `convex_hull` は、NeoLibrary に同じ役割の [Point](Point.md) と [Convex](Convex.md) があるので写していません。中のコメントと書式は元のままです。

競プロ典型 90 問の 041 で、[Convex](Convex.md) で凸包を作ってこの関数に渡す提出が、28 ケースの最大が手元 (M2、pj run --env local) で 43 ms、写しが 32 ms でした (入力と出力を含む値)。
