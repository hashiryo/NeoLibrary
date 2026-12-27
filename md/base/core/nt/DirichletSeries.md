---
title: Dirichlet 級数
documentation_of: ../../neo/base/core/nt/DirichletSeries.hpp
---

数列 $f(1), f(2), \dots$ の Dirichlet 級数の型です。$F(n) = \sum_{i \le n} f(i)$ を $n \le K$ は全部の位置に、$n > K$ は $\lfloor N/n \rfloor$ が同じになる位置だけ持ち、Dirichlet 畳み込み (積)、その商、冪、スカラー倍を $\Theta(N^{2/3} \log^{1/3} N)$ ほどで行います。

```cpp
template <class T> struct DirichletSeries {
 unsigned long long N;
 std::size_t K, L;
 std::vector<T> x, X;

 DirichletSeries(unsigned long long N);              // 0 の級数
 DirichletSeries(unsigned long long N, bool unit);   // 単位元 (f(1) = 1、ほか 0)
 template <class F> DirichletSeries(unsigned long long N, const F& sum);  // sum(n) は F(n)
 T operator()(unsigned long long n) const;  // f(n)、n <= K だけ
 T sum(unsigned long long n) const;         // F(n)
 T sum() const;                             // F(N)

 // 単項 -、+= -= *= /= (スカラーと級数)、+ - * / (スカラーと級数)
 DirichletSeries square() const;
 DirichletSeries pow(unsigned long long M) const;
};

template <class T> DirichletSeries<T> get_1(unsigned long long N);      // 1、zeta(s)
template <class T> DirichletSeries<T> get_mu(unsigned long long N);     // Mobius、1/zeta(s)
template <class T> DirichletSeries<T> get_Id(unsigned long long N);     // n、zeta(s-1)
template <class T> DirichletSeries<T> get_Id2(unsigned long long N);    // n^2、zeta(s-2)
template <class T> DirichletSeries<T> get_d(unsigned long long N);      // 約数の個数、zeta(s)zeta(s-1)
template <class T> DirichletSeries<T> get_sigma(unsigned long long N);  // 約数の和、zeta(s)zeta(s-2)
template <class T> DirichletSeries<T> get_phi(unsigned long long N);    // Euler のトーシェント、zeta(s-1)/zeta(s)
template <class T> DirichletSeries<T> get_1sq(unsigned long long N);    // n が平方数のとき 1、zeta(2s)
template <class T> DirichletSeries<T> get_lambda(unsigned long long N); // Liouville、zeta(2s)/zeta(s)
template <class T> DirichletSeries<T> get_absmu(unsigned long long N);  // 無平方数のとき 1、zeta(s)/zeta(2s)
```

$K = \max(\lceil (N / \log_2 N)^{2/3} \rceil, \lfloor \sqrt{N} \rfloor + 1)$、$L = \lceil N/K \rceil$ です。$f(i)$ は $1 \le i \le K$ を `x[i]` に、$F(n)$ は $n \le K$ を `X[n]`、$n > K$ を `X[K + \lfloor N/n \rfloor]` に置きます。位置の持ち方は [商の列挙と floor(N/i) の配列](quotient.md) の `CumSumQuotient` と同じで、$\lfloor N/i \rfloor$ を double の割り算で取るため $1 \le N < 2^{53}$ が前提です。$T$ は `+`、`-`、`*`、`/` と 0、1 からの構成を持つ型です。$1 / r$ が 0 になる型 (整数など) では、スカラーでの割り算は座標ごとの割り算になります。

`operator()(n)` は $n \le K$ だけで使えます。$f$ を 1 つずつ持つのはそこだけなので、それより大きい $n$ では assert で止めます。`sum(n)` は、$n \le K$ か $n = \lfloor N/j \rfloor$ の形の $n$ で使えます。

## 計算量

- 作る (関数から) のが $\Theta(K + L)$、スカラーとの四則と 2 つの級数の $+$、$-$ も $\Theta(K + L)$ です。
- 積 (`*`) と商 (`/`) と `square()` は $\Theta(N^{2/3} \log^{1/3} N)$ です。$i, j \le K$ の組は `x` に直に足し、それより大きい位置は双曲線の方法で、$i \le \sqrt{n}$ の和と $j \le \sqrt{n}$ の和から $\sqrt{n}$ の重なりを引いて求めます。商は $g(1)$ で割れること ($T$ が体なら $g(1) \ne 0$) が前提です。
- `pow(M)` は、$M = 0$ なら単位元を返します。$M < \sqrt{N}$ なら単位元から $O(\log M)$ 回の積と 2 乗で作ります。$M \ge \sqrt{N}$ では $f = f(1) + g$ ($g(1) = 0$) と分けて $f^M = \sum_{k < n} \binom{M}{k} f(1)^{M-k} g^k$ ($n$ は $2^n > N$ となる最小の $n$) を、$g^k$ を小さい順に掛けて足します。
- `get_1`、`get_Id`、`get_Id2`、`get_1sq` は $\Theta(K + L)$、それ以外の `get_*` は中の積と商と同じ $\Theta(N^{2/3} \log^{1/3} N)$ です。

## 今の Library の版との違い

`number_theory/DirichletSeries.hpp` と同じ口で、算法も同じです。ここに以前挙げていた 3 つの直し (`operator()` の $n \le K$ の assert、`get_1sq` の $i^2 \le K$、`pow` の $X[0] = 0$) は、今の Library にも入ったので、移すときに口を直す所はありません。

## 例

```cpp
using Mint = ZMod<998244353>;
unsigned long long N = 10000000000;

auto phi = get_phi<Mint>(N);      // phi の累積和
auto mu = get_mu<Mint>(N);
auto d = get_1<Mint>(N).square(); // 約数の個数 (zeta(s)^2)
Mint s = d.sum();                 // sum_{i <= N} d(i)
Mint f5 = phi(5);                 // phi(5) (5 <= K)
auto inv = Mint(1) / phi;         // phi の Dirichlet 逆元 (phi * inv = 1)
auto p = phi.pow(3);              // phi の 3 重の畳み込み
```

procon-judge の 3 問に、この型を使う `lib-neo-dirichlet-series.hpp` を足しました。手元 (Apple M2 Max、Apple clang) の全ケース AC で、algo 時間の合計は yuki-1573 が 616 ms、loj-6686 が 1619 ms、yosupo-sum-of-totient-function が 3037 ms です。同じ問題の今の Library の版は 749 ms、2887 ms、4296 ms でした。

## 単独の n の D(n)

単独の $n$ の $D(n)$ を速く出したいときは [divisor_count_sum](../../../algo/count/nt/divisor_count_sum.md) ($O(n^{1/3} \log n)$) を、$\lfloor N/q \rfloor$ の上の $D$ の値がすべて要るときはこの型の `get_d` を使ってください。

単独の $n$ の $\Sigma\sigma(n) = \sum_{i \le n} \sigma(i)$ を速く出したいときは [sigma_sum](../../../algo/count/nt/sigma_sum.md) ($O(n^{1/3} \log n)$、$n < 2^{63}$) を使ってください。

