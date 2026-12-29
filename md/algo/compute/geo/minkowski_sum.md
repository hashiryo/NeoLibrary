---
title: Minkowski 和
documentation_of: ../../neo/algo/compute/geo/minkowski_sum.hpp
---

2 つの凸多角形の Minkowski 和 $\{x + y : x \in a, y \in b\}$ を、$O(N + M)$ で作ります。

```cpp
template <class K> Convex<K> minkowski_sum(const Convex<K>& a, const Convex<K>& b);
```

引数は反時計回りの凸多角形です。どちらかが空なら、空の `Convex` を返します。`K` は座標の型で、procon-judge の提出では `long double` を渡しています。`Convex` を点の集合から作ると辺の途中の点が落ちて狭義凸になるので、そのまま渡せます。`int` の座標では、和の頂点どうしの差が `int` に収まるように、入力の座標の絶対値を $5 \times 10^8$ 以下にします。それより大きい座標は `long long` の座標で渡してください。

辺のベクトルを角度の順に併合し、いちばん下 (同じ高さなら左) の頂点の和から順に足していきます。角度の並べ方は [half_plane_intersection](half_plane_intersection.md) のものを使います。

```cpp
using R= long double;
Convex<R> c= minkowski_sum(Convex<R>(ps), Convex<R>(qs));
long double s= c.area();
```

procon-judge の self-geo-minkowski-sum では、頂点の全ペアの和の凸包との乱択 20,000 ケースと、正 1000 角形などの大きいケース 8 つで一致しました。x64-gcc の合計は 7 ms で、全ペアの和の凸包を作る参照 (70 ms) に対してです。
