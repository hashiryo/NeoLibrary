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

重心分解して、重心を通る組をその重心で数えます。重心の隣から伸びる部分木ごとに、深さの個数の列を作ります。列の短い順に、それまでの部分木の和 (重心を含む) との積を答えに足してから、和に列を足します。こうすると、畳み込みは部分木ごとに 1 回で済みます。

積は、短い方が 64 項以下なら素朴に足します。それより長ければ NTT で求めます。係数の上限が $998244353$ より小さいと分かるときは 1 つの法で、そうでなければ 2 つの法で求めて復元します。

計算量は $O(n \log^2 n)$ です。手元 (M2、SIMDe) で、$n = 2 \times 10^5$ の Library Checker の入力に CPU 時間で 0.16 秒以下でした (2026-12-23)。重心ごとに全体の 2 乗から部分木ごとの 2 乗を引き、2 つの法で回す形では 0.85 秒かかっていました。
