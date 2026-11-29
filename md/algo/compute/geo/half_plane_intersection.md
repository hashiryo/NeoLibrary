---
title: 半平面の共通部分
documentation_of: ../../neo/algo/compute/geo/half_plane_intersection.hpp
---

直線の左側の半平面の共通部分を、$O(N \log N)$ で作ります。

```cpp
template <class K> Convex<K> half_plane_intersection(std::vector<Line<K>> ls);
```

`Line<K>(p, d)` は $\{x : \mathrm{cross}(d, x - p) \ge 0\}$ の半平面を表します。`Line<K>(a, b, c)` で作ると、$a x + b y + c \ge 0$ の半平面になります。引数は値渡しで、中で向きの順に並べ替えます。

交点が有理数になるので、`K` には浮動小数を渡します。共通部分の面積が 0 なら、頂点の無い `Convex` を返します。共通部分が有界でないときは閉じた多角形にならないので、呼ぶ側で有界にしてから渡します。

半平面を向きの順に並べ、両端から要らなくなった半平面を落とします。同じ向きの半平面が複数あるときは、相手の境界の点が自分の外側にあるかで強さを比べ、きつい方だけ残します。法線の大きさに依らない比べ方です。

```cpp
std::vector<Line<long double>> ls(N);
for(auto& l: ls) {
  long double a, b, c;
  std::cin >> a >> b >> c;
  l= Line<long double>(a, b, c);
}
std::cout << std::fixed << std::setprecision(10) << half_plane_intersection(ls).area() << '\n';
```

procon-judge の self-geo-half-plane-intersection では、`Convex::cut` の逐次切断との乱択 45,000 ケースで一致しました。同じ向きの半平面の強さを `cross(d, p)` の生の値で比べていた最初の実装は、法線の大きさが違うと順序が逆になり、12 件で面積が違っていました。
