---
title: 拡張 gcd と逆元
documentation_of: ../../neo/base/core/nt/inv_gcd.hpp
---

拡張 Euclid の互除法の結果と、法 $m$ での逆元を求めます。

```cpp
template <class T> constexpr std::pair<T, T> inv_gcd(T a, T b);
template <class T> constexpr std::pair<T, T> inv_gcd_min(T a, T b);
template <class T> constexpr T inv_mod(T a, T m);
```

`inv_gcd(a, b)` は、$g = \gcd(a, b)$ と、$ax \equiv g \pmod b$ かつ $0 \le x < b / g$ を満たす $x$ の組 $(g, x)$ を返します。$b \ge 1$ が前提です。約束は ACL の `internal::inv_gcd` と同じです。$ax + by = g$ の $y$ が要るときは $y = (g - ax) / b$ で求まります。

`inv_gcd_min(a, b)` は、$ax + by = \gcd(a, b)$ の整数解 $(x, y)$ のうち $|x| + |y|$ が最小のものを返します。同じ最小の解が複数あるときは $x \le y$ のものを返し、それでも 2 つあるときは $|x|$ が小さいほう、さらに小さい $x$ のほうを返します。AOJ の NTL_1_E の選び方にそろえています。`T` は符号つきの 64 bit 以下の整数型で、$b \ge 1$、$a$ は負でもかまいません。

`inv_gcd_min` は、`inv_gcd` の $0 \le x_0 < b / g$ の解から一般解 $x = x_0 + (b/g)t$、$y = y_0 - (a/g)t$ を作り、$t = -3$ から 3 までを比べます。$|x| + |y|$ は $t$ の凸な折れ線で、折れる点は $0 \le x_0 < b/g$ から $-1 < t \le 0$、$|y_0| \le |a|/g + 1$ から $-2 \le t \le 2$ の範囲に入るので、この範囲で最小が決まります。途中の計算は 128 bit で行い、$|a|, |b| < 2^{63}$ でも溢れません。

`inv_mod(a, m)` は、$ax \equiv 1 \pmod m$ かつ $0 \le x < m$ を満たす $x$ を返します。$m \ge 1$ が前提で、$\gcd(a, m) = 1$ でなければ assert で止まります。

`T` は 64 bit 以下の整数型です。符号付きなら $a$ は負でもかまいません ($b$ で割った余りに直してから計算します)。符号なしの 64 bit なら、$2^{64}$ 未満のすべての値を受けます。constexpr なのでコンパイル時にも使えます。

割り算を使わない Stein の方法の拡張版で計算します。値を $2^c$ で割る代わりにもう一方の係数を $2^c$ 倍し (Kaliski の almost inverse と同じ形)、最後に $2^{-k}$ を Montgomery の還元で掛けて戻します。係数はずっと $b$ 以下に収まるので、128 bit の値を持たずに済みます。2 つの数の桁数の差が 8 bit を超えるときは、先に割り算を 1 回します。

64 bit の一様な乱数の組で 1 回 60 ns ほどで、教科書どおりの拡張 Euclid の互除法より 1.8 倍ほど速いです。値は procon-judge の self-gcd-test-inv-gcd-64 の、EPYC 9V45 の x64-gcc の記録です。
