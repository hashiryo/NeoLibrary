---
title: 素数べきの階乗
documentation_of: ../../neo/base/core/nt/factorial_mod_prime_power.hpp
---

素数べき $p^e$ を法とする階乗を求めます。

```cpp
unsigned long long factorial_mod_prime_power(unsigned long long n, unsigned long long p, int e);
```

`factorial_mod_prime_power(n, p, e)` は $n! \bmod p^e$ を返します。$2 \le p$、$1 \le e$、$p^e < 2^{63}$ が前提です。$n!$ が $p^e$ で割り切れるとき、つまり $v_p(n!) \ge e$ のとき (とくに $n \ge p^e$ のとき) は $O(\log n)$ で 0 を返します。そうでないときは $n < p^e$ で、次の鎖をたどります。

$$n! = p^{v_p(n!)} U(n),\qquad U(n) = \prod_{\substack{1 \le i \le n \\ p \nmid i}} i \cdot U(\lfloor n/p \rfloor)$$

$\prod_{p \nmid i \le m} i$ は、$m$ が法 $p^e$ の前半なら $1$ から $m$ までの単元を掛け、後半なら単元の全積 $G$ を $m+1$ から $p^e - 1$ までの単元の積 (尾部) の逆元に掛けて出します。$G$ は奇数の素数べきと 2、4 では $-1$、$2^e$ ($e \ge 3$) では $1$ です。このため、法に近い $n$ では $O(p^e - n)$、小さい $n$ では $O(n)$ になります。$v_p(n!) < e$ のときは $n < p \cdot e + p$ です。

法 $p^e$ まで表を作る形にすると、$p^e$ が $10^9$ に近いときに記憶が 4 GB になります。法ごとの前計算を払えるのは [BinomialCoefficient](../../../algo/compute/nt/BinomialCoefficient.md) のように素数べきの和を $10^6$ 以下に抑えるときだけです。この口は前計算を持たず、法に近い $n$ を速く受ける形にしました。yuki-109 (N! mod M、$M - N \le 10^5$、法は合成数) の提出が使っています。

```cpp
factorial_mod_prime_power(6, 2, 6);  // 16 (6! = 720、720 mod 64 = 16)
factorial_mod_prime_power(5, 5, 1);  // 0 (5! は 5 で割り切れる)
factorial_mod_prime_power(6, 7, 1);  // 6 (6! = 720、720 mod 7 = 6)
```

$p^e \le 2 \times 10^6$ の素数べきで、$n$ を 0 から 300 までと法の近くの 200 点、乱択 50 点について愚直な階乗と一致することを確かめています。$n!$ が $p^e$ で割り切れない範囲 ($v_p(n!) < e$) は、$2^{30}$、$3^{18}$、$5^{13}$、$999983^2$ でも愚直と比べました。素数の法は Wilson の定理 ($(p-1)! \equiv -1$) とも一致します。
