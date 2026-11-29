---
title: 軸平行な線分の交差の数
documentation_of: ../../neo/algo/compute/geo/count_axis_parallel_intersections.hpp
---

x 軸か y 軸に平行な線分の集合で、縦の線分と横の線分が交わる組の数を数えます。

```cpp
template <class K> long long count_axis_parallel_intersections(const std::vector<Segment<K>>& ss);
```

各線分は、両端の x 座標が等しいか、両端の y 座標が等しいことを前提にします。満たさない線分があると `assert` で止まります。`K` は座標の型で、procon-judge の AOJ CGL_6_A の提出では `long long` を渡しています。

x の小さい順に、横の線分の y を左端で Fenwick に足し、右端で引き、縦の線分の x で y の範囲の和を取ります。同じ x では足すのが先で、縦の線分の問い合わせのあとに引くので、端点で接する組も 1 回だけ数えます。計算量は $O(N \log N)$ です。

同じ直線上に線分が並び、端点を共有していると、1 つの交点を 2 組が数えます。その形の入力には使えません。

```cpp
std::vector<Segment<long long>> ss(n);
for(auto& s: ss) std::cin >> s.p >> s.q;
long long c= count_axis_parallel_intersections(ss);
```
