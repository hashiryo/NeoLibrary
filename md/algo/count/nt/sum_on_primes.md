---
title: 素数の上の累乗和と、加法的・乗法的関数の和
documentation_of: ../../neo/algo/count/nt/sum_on_primes.hpp
---

$n$ 以下の素数の $k$ 乗和を、$n \in S = \{\lfloor N/i \rfloor\}$ の所だけに持つ表で作り、それを使って加法的関数と乗法的関数の $N$ までの和を求めます。

```cpp
template <class T> CumSumQuotient<T> power_sum_on_primes(unsigned long long N, std::size_t k);
template <class T> std::vector<CumSumQuotient<T>> sums_of_powers_on_primes(unsigned long long N, std::size_t D);
template <class T, class F> T additive_sum(const CumSumQuotient<T>& P, const F& f);
template <class T, class F> T multiplicative_sum(CumSumQuotient<T> P, const F& f);
```

`power_sum_on_primes` は 1 つの次数 $k$ だけを篩い、$S$ のどの $v$ でも `P(v)` $= \sum_{p \le v} p^k$ になる表を 1 本返します。$0 \le N < 2^{50}$ を受け、範囲の外は assert で止めます。$N = 0$ では、和はすべて 0 になります。$\Theta(N^{3/4}/\log N)$ 時間、$\Theta(\sqrt N)$ の場所です。$k = 0$ ($\pi$) と $k = 1$ (素数の和) は最もよく使うので、$k = 0$ は $p^0 = 1$ の掛け算を省くループにし、$k = 1$ は $p$ を掛けるループにしてあります。自己完結の Lucy_Hedgehog の DP (mod $2^{64}$ の `unsigned long long`) と同じ形で、同じ速さを目指しています。

`sums_of_powers_on_primes` は $k = 0, 1, \ldots, D$ の表を $D + 1$ 本返します。$d$ 本目の表 `P` は、$S$ のどの $v$ でも `P(v)` $= \sum_{p \le v} p^d$ を与えます。$0 \le N < 2^{50}$ を受け、範囲の外は assert で止めます。$N = 0$ では、どの表も和が 0 になります。$\Theta(N^{3/4}/\log N)$ 時間、$\Theta((D + 1)\sqrt N)$ の場所です。1 本の次数だけが要るときは `power_sum_on_primes` のほうが速く、場所も $\sqrt N$ で済みます。

$T$ は加減乗と、1 を足し引きする操作と、$d + 1$ ($d = 0, \ldots, D$) での割り算ができる型です。法 $P$ の剰余環なら $k < P$ (`sums_of_powers_on_primes` は $D < P$) が要ります。整数の型は $k = 0$ のときだけ使えます ($k \ge 1$ では $n(n+1)\cdots(n+k)$ が $T$ からあふれ、割り算も整数の割り算になります)。

`additive_sum(P, f)` と `multiplicative_sum(P, f)` は、`P` が $\sum_{p \le v} f(p, 1)$ の表のとき、$\sum_{n \le N} f(n)$ を返します。`f` は `f(p, e)` で $f(p^e)$ を返す呼び出し可能なものです。加法的な関数は `additive_sum`、乗法的な関数は `multiplicative_sum` に渡します。どちらも $0 \le N < 2^{50}$ を受け、範囲の外は assert で止めます。$N = 0$ では 0 を返します。

$\sum_{n \le N} f(n)$ は次のように求めます。

- `additive_sum` は $f(n) = \sum_{p^e \| n} f(p^e)$ なので、$\sum_{n \le N} f(n) = \sum_{p^e \le N} (f(p, e) - f(p, e - 1)) \lfloor N/p^e \rfloor$ をそのまま足します。$\lfloor N/p \rfloor$ の側は `P` を $\lfloor N/d \rfloor$ が同じ所でまとめて足すので、$\Theta(\sqrt N + \pi(\sqrt N))$ 時間です。
- `multiplicative_sum` は min_25 篩の形です。素数の上で $f(p, 1)$ に一致する完全乗法的な $g$ を取ると、$G(v) = \sum_{n \le v} g(n)$ は `P` をその場で書き換えて、素数 $p$ の大きい順に $G(v) \mathrel{+}= f(p, 1)(G(\lfloor v/p \rfloor) - G(p - 1))$ を $v \ge p^2$ で行うと得られます。そのあと、最小の素因数を $p$、その指数を $e$ に固定して、$p$ より大きい素因数だけを持つ数へ再帰すると、$p^e$ の部分に $f(p, e)$ を使って $\sum_{n \le N} f(n)$ になります。$\Theta(N^{3/4}/\log N)$ 時間です。

表 `P` は `sums_of_powers_on_primes` で作れます。$f(p, 1)$ が $p$ の 1 次式 $a + bp$ なら `a * ps[0] + b * ps[1]`、$p - 1$ なら `ps[1] - ps[0]`、定数 $c$ なら `c * ps[0]` です。

```cpp
using Mint= ZMod<998244353>;
// f(p^e) = a e + b p の和 (yosupo-sum-of-multiplicative-function の形)
auto ps= sums_of_powers_on_primes<Mint>(N, 1);
auto f= [&](unsigned long long p, int e) { return a * Mint(e) + b * Mint(p); };
Mint ans= multiplicative_sum<Mint>(a * ps[0] + b * ps[1], f);

// Σ_{n≤N} φ(n)
auto ps2= sums_of_powers_on_primes<Mint>(N, 1);
auto phi= [](unsigned long long p, int e) { return Mint(p).pow(e) - Mint(p).pow(e - 1); };
Mint tot= multiplicative_sum<Mint>(ps2[1] - ps2[0], phi);

// 素数の和だけが要るとき (spoj-SUMPRIM2、loj-6202 の形)。0 乗の表は作られない。
CumSumQuotient<unsigned __int128> s= power_sum_on_primes<unsigned __int128>(N, 1);
```

畳み込みの形 (Lucy_Hedgehog の DP) は今の Library の `number_theory/sum_on_primes.hpp` と同じです。違いは、`CumSumQuotient` を `neo/base/core/nt/quotient.hpp` のものにしたため、表 `X` が `std::valarray<T>` ではなく `std::vector<T>` になり、`X += 1` の所が要素ごとのループになったことと、`sum()` が $N = 1$ でも $F(N)$ の位置を引くこと、`add` が $i > K + N/i$ の大きい $i$ でも正しく動くことです。`additive_sum` の素数冪のループは、$p^{e+1}$ を掛けると $N$ を超えて 64 bit からあふれる所で、掛ける前に $N/p$ と比べて止めます。

`power_sum_on_primes` も同じ DP で、篩の走査を $k$ の 1 本だけにしたものです。初期値の $2$ 以上 $v$ 以下の $k$ 乗和は、$k = 0$ なら $v - 1$、$k = 1$ なら $v(v+1)/2$、$k \ge 2$ なら `sums_of_powers_on_primes` と同じ第 1 種 Stirling 数の式で作ります。$k \ge 2$ の式は $B_j(v) = v(v+1)\cdots(v+j)/(j+1)$ から $S_j(v)$ を $j$ の小さい順に解くもので、$k$ 次の表 1 本だけを作るときも $j \le k$ の分を途中で使います。

procon-judge の `yosupo-sum-of-multiplicative-function` と `yosupo-sum-of-multiplicative-function-large` に、このヘッダを使う提出 (`lib-neo-multiplicative-sum.hpp`) を置いています。乱択 300 ケース ($N \le 10^{10}$、平方数とその前後、2 の冪を含む) で、今の Library の 3 つの関数と同じ答えを返し、$N \le 10^5$ の 180 ケースは、篩で列挙した素数の累積和と、$n$ を素因数分解した愚直な和とも一致しました。
