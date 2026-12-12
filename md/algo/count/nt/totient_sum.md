---
title: トーシェントの和
documentation_of: ../../neo/algo/count/nt/totient_sum.hpp
---

$\Phi(N) = \sum_{i \le N} \varphi(i)$ を求めます。

```cpp
unsigned __int128 totient_sum(unsigned long long N);
CumSumQuotient<unsigned __int128> totient_sum_table(unsigned long long N);
template <class F> void for_each_totient_sum_table(const std::vector<unsigned long long>& ns, F f);
```

1 つ目の口は $\Phi(N)$ を 1 つ返します。2 つ目の口は $N$ の商の列 $\{\lfloor N/j \rfloor\}$ のすべての点の $\Phi$ を、[CumSumQuotient](../../../base/core/nt/quotient.md) と同じ並びで返します。3 つ目の口は問いの列をまとめて受け、篩を 1 回だけ作って、問いごとの表を 1 つずつ $f$ に渡します。どの口も $N < 2^{50}$ を受け、範囲の外は assert で止めます。$\Phi(N)$ は $N = 10^{10}$ で $2^{64}$ を超えるので、unsigned __int128 で丸めずに返します。法での余りが欲しいときは、返り値を割ってください。

## 1 つの Φ

$\Phi(N) = (1 + \sum_{d \le N} \mu(d) \lfloor N/d \rfloor^2) / 2$ を、mertens と同じ手順で作る Mertens 関数の床の値から求めます。$d \le \sqrt{N}$ は $\mu(d)$ を直に足し、それより大きい $d$ は $\lfloor N/d \rfloor$ ごとにまとめます。$\Theta(N^{2/3})$ 時間と $\Theta(N^{1/2})$ の場所で求めます。procon-judge の yosupo-sum-of-totient-function ($N \le 10^{10}$) では、x64 の CI のランナーで最大 12 ms ほどでした。今の Library の multiplicative_sum の 11 倍ほどの速さです。

## 商の列の上で Φ をまとめて作る

$\lfloor N/d \rfloor$ ($d = 1, \dots, N$) のすべての値の $\Phi$ が要るときは、`totient_sum_table(N)` を使います。たとえば

$$G(N) = \sum_{d=1}^{N} d \left( \Phi\left(\left\lfloor \frac{N}{d} \right\rfloor\right) - 1 \right) = \sum_{d=1}^{N} d\, \Phi\left(\left\lfloor \frac{N}{d} \right\rfloor\right) - \frac{N(N+1)}{2}$$

を出すときは、次のように書きます。

```cpp
const unsigned long long N = 235711131719ull;
const auto t = totient_sum_table(N);  // N の商の列の上に Φ を作る
unsigned __int128 g = 0;
for_each_quotient(N, [&](unsigned long long q, unsigned long long l, unsigned long long r) {
  g += t.sum(q) * ((unsigned __int128)r * (r + 1) / 2 - (unsigned __int128)l * (l + 1) / 2);
});
g -= (unsigned __int128)N * (N + 1) / 2;  // Σ d Φ(⌊N/d⌋) - N(N+1)/2
```

`totient_sum_table(N)` は $\Phi(i)$ を $L = \min(N, 2 \times 10^7)$ まで篩い、$L$ より上の値は

$$\Phi(v) = T(v) - \sum_{d=2}^{v} \Phi\left(\left\lfloor v/d \right\rfloor\right), \qquad T(v) = \frac{v(v+1)}{2}$$

を $v$ の小さい順に、商の区間の和で求めます。篩は奇数だけの線形篩で $\varphi$ を作り、同じ配列の中で累積和に直します。商の列の値はどれも $\lfloor N/(jd) \rfloor$ の形なので、必要な $\Phi$ はこの順ですべて前にそろっています。費用は篩の $L$ と、$v > L$ の和の $O(N/\sqrt L)$ です。この 2 つの和は $L = (2N)^{2/3} \approx 1.6 N^{2/3}$ の所で最小になりますが、記憶が $8L$ byte なので $L$ は $2 \times 10^7$ (160 MB) で切っています。$N = 2.35 \times 10^{11}$ では $v > L$ の区間の数が約 $2.1 \times 10^8$、記憶は $8L + 16(2\lfloor\sqrt N\rfloor + 1)$ byte です。手元の M2 Max で $N = 2.35 \times 10^{11}$ の表が 0.58 s、そこから $G(N)$ を出す全体で 0.59 s ほどでした (2026-12-12、load average 5.9)。procon-judge の luogu-SP19985 (GCDEX2) の lib-neo がこの形を使っています。

### 問いが多いとき

問いの $N$ が複数あるときは、`for_each_totient_sum_table` を使うと篩を 1 回で済ませられます。

```cpp
std::vector<unsigned long long> ns = /* 問い */;
for_each_totient_sum_table(ns, [&](const CumSumQuotient<unsigned __int128>& t) {
  // t.N が問いの N で、t.sum(q) が Φ(q) (q は t.N の商の列の値)
});
```

`for_each_totient_sum_table(ns, f)` は $\Phi(i)$ を $L = \min(\max ns, 2 \times 10^7)$ まで 1 回だけ篩い、問いごとの表を 1 つずつ $f$ に渡します。表は問いごとに $16(2\lfloor\sqrt n\rfloor + 1)$ byte あり、問いの数だけ積むと記憶が問いの数に比例して増えるので、積まずに渡します。問いがすべて $L$ 以下なら、問いごとの計算は商の値の数 ($2\sqrt n$ ほど) だけです。

### DirichletSeries の get_phi との使い分け

[Dirichlet 級数](../../../base/core/nt/DirichletSeries.md) の `get_phi<unsigned __int128>(N)` でも、$N$ の商の列の上に $\Phi$ を作れます。$N$ ごとに 1 つ作り、`sum(q)` で引きます。$\Theta(N^{2/3} \log^{1/3} N)$ で、$N = 2.35 \times 10^{11}$ では手元の M2 Max の構築が 1.2 s、記憶が 110 MB ほどでした (2026-12-12、load average 13)。整数の $\Phi$ を商の列の上に作るだけなら `totient_sum_table` のほうが速く (同じ $N$ で 0.58 s)、問いが多いときは篩を共有できる `for_each_totient_sum_table` を使えます。`get_phi` は、$\Phi$ を `ZMod` の値で作る場合や、ほかの Dirichlet 級数と積・商で組み合わせる場合に使ってください。`get_phi` は $N < 2^{53}$ を受け、`totient_sum_table` は $N < 2^{50}$ を受けます。

`DirichletSeriesQuotient` も商の列の上で計算しますが、`inv()` が `T::inv()` を要求するので `ZMod` 専用で、整数の $\Phi$ は作れません。
