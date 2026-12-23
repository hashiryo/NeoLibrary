---
title: 三角形の内部の点の数
documentation_of: ../../neo/algo/compute/geo/count_points_in_triangle.hpp
---

点の集合 `a` の 3 点が作る三角形の内部 (境界を除く) にある、点の集合 `b` の点の数を、クエリごとに返します。

```cpp
template <class K>
std::vector<int> count_points_in_triangle(
    const std::vector<Point<K>>& a,
    const std::vector<Point<K>>& b,
    const std::vector<std::array<int, 3>>& qs);
```

各クエリは `a` の 3 点の添字です。3 点が一直線のときは 0 を返します。

## 仕組み

点を辞書順に並べます。`a` の 2 点 $i < j$ のすべてについて、辞書順で $i$ と $j$ の間にある `b` の点のうち、直線 $ij$ より下にあるものの数と、直線の上にあるものの数を先に数えておきます。

$i < j < k$ の三角形では、内部の点の数を次のように求めます。

- $j$ が辺 $ik$ より上にあるとき：$ij$ の下の数と $jk$ の下の数の和から、$ik$ の下の数と $ik$ の上に載る数を引く。
- $j$ が辺 $ik$ より下にあるとき：$ik$ の下の数から、$ij$ と $jk$ のそれぞれの下の数と載る数、$j$ と同じ座標の点の数を引く。

座標の幅と高さがどちらも $2^{31}$ 未満なら、64 bit の積を AVX2 で 4 個ずつ比べます。それより広い整数と浮動小数点数は、外積の符号を 1 点ずつ見ます。

AVX2 の命令を使うので、判定サイトで有効になっていなければ `#pragma GCC target` で有効にしてください ([simd](../../../base/core/util/simd.md))。

計算量は $O(N^2 M + Q)$ 時間、$O(N^2)$ メモリです ($N = |a|$、$M = |b|$)。手元 (M2、SIMDe) で、$N = M = 500$、$Q = 10^6$ に 27 ms かかります (2026-12-23)。前は、辺ごとに左側の点をビット列で持ち、3 辺の積を数えていました。
