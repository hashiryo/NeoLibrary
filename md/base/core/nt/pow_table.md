---
title: 冪の表
documentation_of: ../../neo/base/core/nt/pow_table.hpp
---

$i^d$ ($0 \le i \le n$) の表を作ります。

```cpp
template <class T> std::vector<T> pow_table(int n, unsigned long long d);
```

$0^0 = 1$ とします。`T` は掛け算を持つ型 (`ZMod` など) で、整数から作れることが要ります。補間 (`neo/algo/compute/poly/lagrange.hpp`) と合わせて、べき乗和や $\sum r^i i^d$ を求めるときに使います。

## 中身

$i^d$ は完全乗法的なので、素数 $p$ だけ $p^d$ を冪で求め、[multiplicative_table](multiplicative_table.md) と同じ区画ごとの篩で、$n^d = (n/p)^d p^d$ として配ります。

`ZMod` (法は奇数) では、区画の素数を集め、32 個ずつ AVX2 の Montgomery の積で冪を求めます (8 個ずつの 4 本を並べて待ちを隠す)。偶数の欄 $(2k)^d = k^d 2^d$ も 8 個ずつ求めます。
