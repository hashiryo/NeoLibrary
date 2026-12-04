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

`Int` は符号つきの整数の型です。ノルムを `Int` で計算するので、$|a|$ と $|b|$ が $3 \times 10^9$ 未満なら `long long` に収まります。`gcd(x, 0)` は $x$、`gcd(0, 0)` は 0 を返します。答えには単位 $\pm 1, \pm i$ 倍の不定性があります。

`gcd` は Stein の方法 (2 進 gcd) の $\mathbb{Z}[i]$ 版で、割り算を使いません。$a + bi$ が $1 + i$ で割り切れるのは $a$ と $b$ の偶奇が同じときで、商は $\frac{a+b}{2} + \frac{b-a}{2}i$ です。まず両方から $1+i$ を割れるだけ割って奇数にし、ノルムの大きいほうから小さいほうの単位倍を引きます。両方が奇数なら差は必ず $1+i$ で割れるので、引いたあとにまた $1+i$ を割れるだけ割ります。これを繰り返すとノルムが減って止まります。共通に持っていた $1+i$ は最後に掛け戻します。

引くときは 4 つの単位 $\pm 1, \pm i$ のうち差のノルムが最小になるものを選びます。単位を掛けないと、$x = 1$、$y = i$ のようにノルムが等しいときに差のノルムが増えて回り続けます。$|x| \ge |y|$ なら 4 つの候補が円周を 90 度ずつ分けるので、最小のノルムは $|x|$ より小さくなります。最小の単位は $\mathrm{Re}(x \bar y)$ と $\mathrm{Im}(x \bar y)$ の絶対値の大きいほうの符号で決まり、掛け算 4 回と比較だけで求まります。1 段の手間は $O(1)$ で、段の数はノルムのビット数に比例します。

procon-judge の yosupo-gcd-of-gaussian-integers ($T = 10^5$、$|a|, |b| \le 10^9$) の提出が使っています。
