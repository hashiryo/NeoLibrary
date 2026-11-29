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
- `pow(M)` は、$M < \sqrt{N}$ なら単位元から $O(\log M)$ 回の積と 2 乗で作ります。$M \ge \sqrt{N}$ では $f = f(1) + g$ ($g(1) = 0$) と分けて $f^M = \sum_{k < n} \binom{M}{k} f(1)^{M-k} g^k$ ($n$ は $2^n > N$ となる最小の $n$) を、$g^k$ を小さい順に掛けて足します。
- `get_1`、`get_Id`、`get_Id2`、`get_1sq` は $\Theta(K + L)$、それ以外の `get_*` は中の積と商と同じ $\Theta(N^{2/3} \log^{1/3} N)$ です。

## 今の Library の版との違い

`number_theory/DirichletSeries.hpp` と同じ口にしました。中身は同じ算法で、直した所が 3 つあります。

- `operator()(n)` が $n > K$ で `x[K + N/n]` を読んでいました。`x` の大きさは $K + 1$ なので範囲外です。assert で止めるようにしました。
- `get_1sq` が $K + 1$ の平方数のとき `x[K + 1]` に書いていました (これも範囲外)。$i^2 \le K$ に直しました。
- `pow(M)` の $M \ge \sqrt{N}$ の道で、小さい側の累積和 `X[1..K]` がどれも $f(1)$ だけ小さくなっていました ($X[0]$ を $-f(1)$ にしたまま、$X[i] = X[i-1] + x[i]$ で組み直していたため)。$X[0] = 0$ に直しました。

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
