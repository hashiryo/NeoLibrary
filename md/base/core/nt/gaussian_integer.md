---
title: ガウス整数とその gcd
documentation_of: ../../neo/base/core/nt/gaussian_integer.hpp
---

ガウス整数 $\mathbb{Z}[i] = \{a + bi \mid a, b \in \mathbb{Z}\}$ の型と、その最大公約数です。

```cpp
template <class Int> struct GaussianInteger {
 Int a, b;
 GaussianInteger(Int a, Int b);
 // +、-、*、単項 -、+=、-=、*=、==、!=
 Int norm() const;  // a^2 + b^2
};

template <class Int> GaussianInteger<Int> gcd(const GaussianInteger<Int>& x, const GaussianInteger<Int>& y);
```

`Int` は符号つきの整数の型です。`norm` は `Int` で計算するので、$|a|$ と $|b|$ が $3 \times 10^9$ 未満なら `long long` に収まります。`gcd(x, 0)` は $x$、`gcd(0, 0)` は 0 を返します。答えには単位 $\pm 1, \pm i$ 倍の不定性があります。

`gcd` は $\mathbb{Z}[i]$ の Euclid の互除法です。$x$ を $y$ で割る商は、$x / y = x \bar y / |y|^2$ の実部と虚部をそれぞれ最も近い整数に丸めたもので、余りのノルムは $|y|^2$ の半分以下になります。段の数はノルムのビット数に比例し、1 段の手間は $O(1)$ です。成分は `double` で持ち、商は double で求め、余り $x - qy$ は fma で求めます。$|a|$、$|b|$ が $2^{50}$ 未満なら、余りは $2^{53}$ 未満の整数になって丸めが入りません (商の計算の掛け算は $2^{53}$ を超えることがあります)。

`Int` が 64 bit より大きい型 (`__int128`) のときは、割り算を使わない Stein の方法 (2 進 gcd) の $\mathbb{Z}[i]$ 版を使います。$1 + i$ で割れるだけ割って両方を奇数にし、ノルムの大きいほうから小さいほうの単位倍を引くことを繰り返します。

procon-judge の yosupo-gcd-of-gaussian-integers ($T = 10^5$、$|a|, |b| \le 10^9$) の提出が使っています。
