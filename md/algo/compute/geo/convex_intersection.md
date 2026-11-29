---
title: 凸多角形どうしの共通部分
documentation_of: ../../neo/algo/compute/geo/convex_intersection.hpp
---

2 つの凸多角形の共通部分を、$O(N + M)$ で作ります。

```cpp
template <class K> Convex<K> convex_intersection(const Convex<K>& a, const Convex<K>& b);
```

引数は反時計回りの凸多角形です。返るのは共通部分の凸多角形で、面積が 0 のとき (空、点、線分) は頂点の無い `Convex` を返します。`a` か `b` の頂点が 3 個未満のときも空を返します。

交点が有理数になるので、`K` には浮動小数 (`long double`) を渡します。

凸多角形の辺の向きは角度の順に並んでいるので、2 つの辺の列を角度で併合し、半平面の共通部分を求める手順 ([half_plane_intersection](half_plane_intersection.md)) にそのまま渡します。向きの並べ方も同じものを使います。

```cpp
using R= long double;
Convex<R> c= convex_intersection(Convex<R>(ps), Convex<R>(qs));
long double s= c.area();  // 空なら 0
```

procon-judge の self-geo-convex-intersection では、`Convex::cut` の逐次切断との乱択 20,000 ケースと、正 1000 角形などの大きいケース 8 つで一致しました。x64-gcc の合計は 6 ms で、辺の交点と頂点を両方の多角形の内外で調べる参照 (16 ms) に対してです。
