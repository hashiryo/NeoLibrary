---
title: 乱数 (rng)
documentation_of: ../../neo/base/core/util/rng.hpp
---

提出から使う一様な乱数です。

```cpp
unsigned long long rng();                       // 64 bit 全体
unsigned long long rng(unsigned long long lim);  // [0, lim)
long long rng(long long l, long long r);         // [l, r)
```

状態はヘッダの中の inline の変数に 1 つ持ち、最初に使ったときに `std::random_device` で種を決めます。実行するたびに種が変わるので、同じプログラムでも列は実行ごとに変わります。3 つの関数は同じ状態を進めるので、混ぜて呼んでも列は 1 本です。

`rng(lim)` は、128 bit の積の上 64 bit を取って範囲に写します。`lim` で割った余りを使わないので、割り算が要らず、偏りも $2^{-64}$ より小さくなります。`lim >= 1` が前提です。

`rng(l, r)` は `rng(r - l)` に `l` を足したものです。`r > l` が前提です。

```cpp
// 2 以上 M 未満の乱数を 2 つ並べた値を持つ配列
for(auto& x: hash) x= {rng(2, M - 1), rng(2, M - 1)};
```

1 回の呼び出しは xorshift のシフト 2 回で、$O(1)$ です。状態はプログラムで 1 つなので、スレッドを分けて使うときは、それぞれのスレッドで別の状態を持たせてください。
