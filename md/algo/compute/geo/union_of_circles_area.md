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

```cpp
using R= long double;
std::vector<Circle<R>> cs(N);
for(auto& c: cs) std::cin >> c.o >> c.r;
std::cout << std::fixed << std::setprecision(10) << union_of_circles_area(cs) << '\n';
```

procon-judge の self-geo-union-of-circles では、円の交点の x で区切って縦の切片の合併を積分する別の方法と、1 円・2 円の 2,000 ケースと $N \le 10$ の乱択 3,000 ケースで一致しました。2 円のケースは `intersection_area` とも比べています。
