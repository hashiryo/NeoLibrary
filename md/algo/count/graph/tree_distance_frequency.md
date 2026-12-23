---
title: 木の距離の頻度表
documentation_of: ../../neo/algo/count/graph/tree_distance_frequency.hpp
---

木の頂点の組 $\{u, v\}$ ($u \neq v$) を、距離ごとに数えます。

```cpp
template <EdgeRange Es> std::vector<long long> tree_distance_frequency(int n, const Es& es);
```

`es` は木の $n - 1$ 本の辺で、要素は構造化束縛で 2 つの端点に分けられる型なら何でもかまいません ([EdgeRange](../../../base/core/graph/EdgeRange.md))。返り値は大きさ $n$ で、$d$ 番目が距離 $d$ の組の数です。0 番目は 0 です。

畳み込みの核を使うので、呼ぶ側で [ntt.hpp](../../../base/core/convolve/ntt.md) などを include してください。

```cpp
#include "neo/algo/count/graph/tree_distance_frequency.hpp"
#include "neo/base/core/convolve/ntt.hpp"

std::vector<std::pair<int, int>> es = {{0, 1}, {1, 2}, {1, 3}};
auto cnt = tree_distance_frequency(4, es);  // {0, 3, 3, 0}
```

## 仕組み

0 を根にして、各頂点から高さが最大の子へ進む鎖 (長鎖) に木を分けます。祖先と子孫の組は、深さが $d$ 以上の頂点の数がそのまま距離 $d$ の組の数です。ほかの組は、最も浅い共通の祖先が乗る鎖ごとに数えます。鎖の $i$ 番目の頂点から下がる、鎖でない子の部分木の深さの個数の列を $B_i$ とします。

- 同じ頂点から下がる子どうしは、高さの低い順にまとめて畳み込みます。
- 違う頂点 $i < j$ の組は、鎖の位置で分割統治し、左の半分の $B_i$ と、右の半分の鎖の頂点と $B_j$ を畳み込みます。

鎖でない子の高さの和は $n$ 以下なので、全体で $O(n \log^2 n)$ です。直線に近い木では畳み込みが要らず、ランダムな木のように高さが低ければ小さい畳み込みだけになります。

積は、短い方の 0 でない項が 64 個以下なら素朴に足します。それより多ければ NTT で求めます。係数の上限が $998244353$ より小さいと分かるときは 1 つの法で、そうでなければ 2 つの法で求めて復元します。

手元 (M2、SIMDe) で、$n = 2 \times 10^5$ の Library Checker の 20 入力の CPU 時間は最大 76 ms でした (2026-12-23)。重心分解して部分木ごとに畳み込む形では、同じ入力で最大 212 ms でした。
