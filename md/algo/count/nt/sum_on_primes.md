---
title: 素数の上の累乗和と、加法的・乗法的関数の和
documentation_of: ../../neo/algo/count/nt/sum_on_primes.hpp
---

$n$ 以下の素数の $k$ 乗和を、$n \in S = \{\lfloor N/i \rfloor\}$ の所だけに持つ表で作り、それを使って加法的関数と乗法的関数の $N$ までの和を求めます。

すべての商の点での乗法的関数の和が要るときは、[MultiplicativePrefixSums](MultiplicativePrefixSums.md) を直接使ってください。ここの関数も、`multiplicative_sum` と、$N \ge 2^{25}$ の素数の累乗和は、中でそれを使います。

```cpp
template <class T> CumSumQuotient<T> power_sum_on_primes(unsigned long long N, std::size_t k);
template <class T> std::vector<CumSumQuotient<T>> sums_of_powers_on_primes(unsigned long long N, std::size_t D);
template <class T, class F> T additive_sum(const CumSumQuotient<T>& P, const F& f);
template <class T, class F> T multiplicative_sum(const CumSumQuotient<T>& P, const F& f);
```

`power_sum_on_primes` は 1 つの次数 $k$ だけを篩い、$S$ のどの $v$ でも `P(v)` $= \sum_{p \le v} p^k$ になる表を 1 本返します。$0 \le N < 2^{50}$ を受け、範囲の外は assert で止めます。$N = 0$ では、和はすべて 0 になります。$\Theta(N^{3/4}/\log N)$ 時間、$\Theta(\sqrt N)$ の場所です。$k = 0$ ($\pi$) と $k = 1$ (素数の和) は最もよく使うので、$k = 0$ は $p^0 = 1$ の掛け算を省くループにし、$k = 1$ は $p$ を掛けるループにしてあります。自己完結の Lucy_Hedgehog の DP (mod $2^{64}$ の `unsigned long long`) と同じ形で、同じ速さを目指しています。$k = 0$ の素数は表の差 ($p$ が素数なら $X[p] - X[p-1] = 1$) で見つけるので `enumerate_primes` を呼びません。$k \ge 1$ は $p^k$ が法で 0 になりうるので `enumerate_primes` を使います。

`sums_of_powers_on_primes` は $k = 0, 1, \ldots, D$ の表を $D + 1$ 本返します。$d$ 本目の表 `P` は、$S$ のどの $v$ でも `P(v)` $= \sum_{p \le v} p^d$ を与えます。$0 \le N < 2^{50}$ を受け、範囲の外は assert で止めます。$N = 0$ では、どの表も和が 0 になります。$\Theta(N^{3/4}/\log N)$ 時間、$\Theta((D + 1)\sqrt N)$ の場所です。1 本の次数だけが要るときは `power_sum_on_primes` のほうが速く、場所も $\sqrt N$ で済みます。篩は、同じ素数の間は次数の表を 1 本のループで更新します (次数 0 の表は $p^0 = 1$ なので掛け算を省きます)。素数の判定は次数 0 の表の差で行うので、`enumerate_primes` を呼びません。

$T$ は加減乗と、等号比較 (`==`) と、1 を足し引きする操作と、$d + 1$ ($d = 0, \ldots, D$) での割り算ができる型です。等号比較は、素数の判定と、割り算を掛け算に直してよい型かの判定に使います。法 $P$ の剰余環なら、割る数の $d + 1$ ($1 \le d \le D$) が $P$ と互いに素であること (素数の法 $P$ なら $D < P - 1$) が要ります。整数の型は $k = 0$ のときだけ使えます ($k \ge 1$ では $n(n+1)\cdots(n+k)$ が $T$ からあふれ、割り算も整数の割り算になります)。割る数 $d + 1$ は、剰余環なら $1/(d + 1)$ を先に作って掛け、整数の型なら割り算のままにします。

`additive_sum(P, f)` と `multiplicative_sum(P, f)` は、`P` が $\sum_{p \le v} f(p, 1)$ の表のとき、$\sum_{n \le N} f(n)$ を返します。`f` は `f(p, e)` で $f(p^e)$ を返す呼び出し可能なものです (`multiplicative_sum` は $e \ge 2$ でだけ呼びます)。加法的な関数は `additive_sum`、乗法的な関数は `multiplicative_sum` に渡します。どちらも $0 \le N < 2^{50}$ を受け、範囲の外は assert で止めます。$N = 0$ では 0 を返します。

$\sum_{n \le N} f(n)$ は次のように求めます。

- `additive_sum` は $f(n) = \sum_{p^e \| n} f(p^e)$ なので、$\sum_{n \le N} f(n) = \sum_{p^e \le N} (f(p, e) - f(p, e - 1)) \lfloor N/p^e \rfloor$ をそのまま足します。$\lfloor N/p \rfloor$ の側は `P` を $\lfloor N/d \rfloor$ が同じ所でまとめて足すので、$\Theta(\sqrt N + \pi(\sqrt N))$ 時間です。
- `multiplicative_sum` は、表を昇順に並べ直して `MultiplicativePrefixSums` の `prefix_sum` に渡します。$O(N^{3/4}/\log N)$ 時間、$O(\sqrt N)$ の場所です。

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

素数の累乗和の篩は、$N$ の大きさで 2 つを使い分けます。$N \ge 2^{25}$ では `MultiplicativePrefixSums` の `prime_prefix_sums` に、続いた 4 つまでの次数を組にした値の型 (`PrimePowerSums`) を渡します。それより小さい $N$ では、次の篩が速いです。

篩の走査は、同じ素数の間は次数の表を 1 本のループで更新します。小さい方の表 ($v \le K$) は $\lfloor v/p \rfloor$ が同じ $v$ を組にします。大きい方の表のうち $v/p$ が小さい方の表にある所は $\lfloor N/(np) \rfloor$ が同じ $n$ を組にし、$\lfloor N/(np) \rfloor \le \sqrt{N/p}/3$ の所 (組の長さがそろう所) でだけ組に分けます。組ごとに表の値の差と $p^d$ の掛け算を 1 回だけ計算し、組の中は足し引きだけで直します。次数の数がコンパイル時に決まる $D \le 3$ は次数を展開した形で回し、$D \ge 4$ は同じ形のまま次数を実行時に回します。$T$ が法の剰余環なら、初期値の $d + 1$ で割る所も $1/(d + 1)$ を先に作って掛けます。

`power_sum_on_primes` も同じ DP で、篩の走査を $k$ の 1 本だけにしたものです。初期値の $2$ 以上 $v$ 以下の $k$ 乗和は、$k = 0$ なら $v - 1$、$k = 1$ なら $v(v+1)/2$、$k \ge 2$ なら `sums_of_powers_on_primes` と同じ第 1 種 Stirling 数の式で作ります。$k \ge 2$ の式は $B_j(v) = v(v+1)\cdots(v+j)/(j+1)$ から $S_j(v)$ を $j$ の小さい順に解くもので、$k$ 次の表 1 本だけを作るときも $j \le k$ の分を途中で使います。$k \ge 1$ は $k = 1$ と同じ篩の関数を使います。

手元 (M2) で、2026-12-26 までの実装 (どの $N$ でも上の篩と min_25 篩) と、計算だけの時間を同じプログラムで比べました。値の型は、素数の個数が `unsigned long long`、ほかは `ZMod` です。

| 関数 | $N = 10^6$ | $N = 10^9$ | $N = 10^{12}$ |
| --- | --- | --- | --- |
| `power_sum_on_primes(N, 0)` | 0.04 → 0.04 ms | 3.3 → 2.9 ms | 354 → 155 ms |
| `sums_of_powers_on_primes(N, 1)` | 0.09 → 0.09 ms | 7.4 → 5.7 ms | 511 → 355 ms |
| `sums_of_powers_on_primes(N, 3)` | 0.19 → 0.19 ms | 18.4 → 9.6 ms | 1642 → 664 ms |
| `multiplicative_sum` | 0.12 → 0.07 ms | 6.5 → 2.8 ms | 528 → 199 ms |

procon-judge の `yosupo-sum-of-multiplicative-function` と `yosupo-sum-of-multiplicative-function-large` に、このヘッダを使う提出 (`lib-neo-multiplicative-sum.hpp`) を置いています。$N \le 2 \times 10^6$ の乱択と素数・平方数の前後、$2^{32}$・$2^{40}$・$10^{10}$・$10^{11}$・$10^{13}$ の前後で、$D = 0, \ldots, 3$ の表と `power_sum_on_primes`、`multiplicative_sum` の φ・μ・約数の個数・σ・id と `additive_sum` の Ω が、法が奇数と偶数の `ZMod`・`u64`・`u128` などの型で、篩で列挙した素数の累積和と $n$ を素因数分解した愚直な和に一致しました (食い違い 0 件)。$N \le 10^7$ の素数の累乗和も愚直と一致します。
