---
title: 円の和集合の面積
documentation_of: ../../neo/algo/compute/geo/union_of_circles_area.hpp
---

円の和集合の面積を求めます。計算量は $O(N^2 \log N)$ です。

```cpp
template <class R> R union_of_circles_area(std::vector<Circle<R>> cs);
```

`R` は浮動小数です。引数は値渡しで、中で並べ替えて同じ円を 1 つにします。

各円の周のうち、他のどの円の内側にも入らない弧を集め、Green の定理で面積にします。円 $i$ の周のうち円 $j$ の内側に入る偏角の区間を作り、区間の和集合に入らない所だけを足します。円 $i$ が円 $j$ の中にあるときは、円 $i$ の周は 1 点を除いて $j$ の内側なので、何も足しません。

弧の寄与は、周が交わる円を union-find でまとめた成分ごとに、弧を残した円の中心の外接矩形の中心を基準点にして足します。基準点からの中心の位置を $(x, y)$、半径を $r$、弧の偏角を $a$ から $b$ とすると、寄与は $\frac{1}{2}(r^2 (b - a) + r x (\sin b - \sin a) - r y (\cos b - \cos a))$ です。円の中心の座標が半径に比べて大きいとき、原点からの座標で足すと $r x$ と $r y$ の項の大きい値どうしが打ち消し合って桁が落ちるので、基準点からの座標に直します。成分ごとに基準点を取るので、離れた塊が複数あっても誤差はそれぞれの塊の広がりで決まります。

足し上げの誤差は `R` の機械イプシロン $\varepsilon$ に比例し、成分の中心の広がり $D$ と半径 $r$ の比と弧の数で決まります。中心の座標の絶対値にはよりません。20 から 60 個の円（半径 0.5 から 3）の群れを 50 桁で計算した値と比べた相対誤差の最大は、`double`（$\varepsilon \approx 2.2 \times 10^{-16}$）で、平行移動 10^9 で $4.2 \times 10^{-16}$、10^8 離れた 2 つの群れで $4.8 \times 10^{-16}$、長さ 60 の鎖で $1.1 \times 10^{-15}$、ほぼ接する円で $1.0 \times 10^{-13}$ でした。ほぼ接する円の値は、弧の端の角度を $\arccos$ で作る所の誤差で決まります。`long double` が `double` と同じ幅の環境（arm など）では同じ値で、80 ビットの環境ではさらに小さくなります。

```cpp
using R= long double;
std::vector<Circle<R>> cs(N);
for(auto& c: cs) std::cin >> c.o >> c.r;
std::cout << std::fixed << std::setprecision(10) << union_of_circles_area(cs) << '\n';
```

procon-judge の self-geo-union-of-circles では、円の交点の x で区切って縦の切片の合併を積分する別の方法と、1 円・2 円の 2,000 ケースと $N \le 10$ の乱択 3,000 ケースで一致しました。2 円のケースは `intersection_area` とも比べています。
