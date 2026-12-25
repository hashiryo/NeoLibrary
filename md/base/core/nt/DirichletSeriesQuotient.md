---
title: 商の列の上の Dirichlet 級数
documentation_of: ../../neo/base/core/nt/DirichletSeriesQuotient.hpp
---

Dirichlet 級数を、商の列 $Q_N = \{\lfloor N/x \rfloor\}$ の上の累積和だけで持つ型です。同じ計算をもっと速く (x64 で 2〜3 割) 行い、割り算も持つ [DirichletPrefixSums](DirichletPrefixSums.md) もあります。$f$ の値は $i \le K = \lfloor\sqrt N\rfloor$ だけ差分で戻せるので、[CumSumQuotient](quotient.md) と同じ並び ($F(n)$ を $n \le K$ は `X[n]`、$n > K$ は `X[K + N/n]`) に置きます。

```cpp
template <class T> struct DirichletSeriesQuotient {
 CumSumQuotient<T> c;  // F on Q_N
 explicit DirichletSeriesQuotient(unsigned long long N);
 explicit DirichletSeriesQuotient(const CumSumQuotient<T>& c);
 T sum(unsigned long long n) const;  // F(n)、n は Q_N の要素
 T sum() const;                      // F(N)
 DirichletSeriesQuotient operator*(const DirichletSeriesQuotient& r) const;  // 畳み込み h = f * g
 DirichletSeriesQuotient inv() const;                                        // Dirichlet 逆元 (f(1) が逆元を持つこと)
};
```

[DirichletSeries](DirichletSeries.md) との違いは、$\sqrt N$ より下の値をすべて持たず、$Q_N$ の上だけで計算することです。`DirichletSeries` の関数のコンストラクタは $1 \le i \le K$ ($K$ は $\sqrt N$ より大きい) の全部で $f$ を呼ぶので、$Q_N$ の上の累積和だけを与える Library Checker の `dirichlet_convolution_and_prefix_sums` のような問題には使えません。ここでは $K = \lfloor\sqrt N\rfloor$ として、$Q_N$ の要素だけを持ちます。

**畳み込みも逆元も $O(N^{2/3})$。** $H(x) = \sum_{ab \le x} f(a) g(b)$ を、$x \le K$ は約数の上の和で求めます。$x = \lfloor N/z \rfloor$ ($z \le L = \lfloor N/(K+1) \rfloor$) は、$c = \lfloor N^{1/3} \rfloor$ として次の式で求めます。

- $z \le c$ は双曲線の方法で、$s = \lfloor\sqrt x\rfloor$ として $H(x) = \sum_{a \le s} (f(a) G(x/a) + g(a) F(x/a)) - F(s) G(s)$ です。
- $z > c$ は $v = \lfloor N/z^2 \rfloor$ ($v < z$) で分けて、$H(x) = \sum_{a \le v} (f(a) G(x/a) + g(a) F(x/a)) + I(z) - F(v) G(z) - G(v) F(z)$ です。$I(z)$ は $a, b \le z$ かつ $abz \le N$ の組の $f(a) g(b)$ の和で、$z$ を 1 つ進めるごとに、新しく入る組を足し、$ab$ が $N/z$ を超えた組を引いて保ちます。

どちらの和も、$x/a$ が $K$ より大きい項 ($a \le L/z$) は、大きい側の累積和を使って最後に $z$ の大きい順に足します。残りの項は、$a < b \le \sqrt{N/a}$ の組 $(a, b)$ ごとに $t = \lfloor N/(ab) \rfloor$ を 1 回だけ求め、$z = a$ の和、$z = b$ の和、$I$ から組を引く位置 $t$ の 3 か所に配ります。組の数は $O(N^{2/3})$ です。$t$ を幅 32768 の帯に分けて回すので、1 つの帯で読み書きする場所は帯の中に収まり、キャッシュに載ります。方法は reinsirk さんの [Dirichlet_Prefix_Sums](https://github.com/reinsirk/sirkit-cpp-library) (CC0) の考え方によります。

**逆元も同じ形です。** $g(i) = -\frac{1}{f(1)}\sum_{j \ge 2} f(j) g(i/j)$ を $i \le K$ の昇順に (約数を倍数へ配って) 求めると、組を配る段は畳み込みと同じになります。最後の段で、$H(x) = 1$ から $G(x)$ を解きます。

**積の和は 64 bit に溜めます。** $T$ が `ZMod` (法 $M < 2^{30}$) のときは、値を `unsigned` に写して、2 つの積の和 ($2^{61}$ 未満) を `unsigned long long` に足し、$2^{63}$ を越えたら $2^{62}$ 以上の $M$ の倍数を引きます。$\lfloor d/b \rfloor$ は、$N < 2^{49}$ かつ $b \le \min(K, 2^{18})$ なら逆数の表と `double` の積で求め (誤差が $1/(2b)$ 未満なので、切り捨てが狂いません)、それより大きい $b$ では整数の割り算です。組を配るループは、$T$ が `ZMod` で逆数の表を使う $b$ の範囲では AVX2 で 4 組ずつ回します。$(F(t), G(t))$ と $t$ に配る和を 16 byte の 1 つの組に置き、4 つの組を 128 bit ずつ読んで並べ替えます。$b \le \sqrt d$ なら連続する $b$ の $t$ はどれも違うので、4 組の書き込みはぶつかりません。$T$ が `long long` などのときは $T$ のまま和を取り、畳み込みの口は変わりません。`inv()` は $T$ が `inv()` を持つ型 (`ZMod` など) で使え、$f(1)$ が逆元を持つことが要ります。`long long` のように `inv()` を持たない型では `inv()` は組めません。

手元 (Apple M2、AVX2 は SIMDe) で $N = 10^{12}$ の畳み込みが、前の形 (商ごとに双曲線の方法で数え、残りの組を桶に配る形) の 797 ms から 405 ms になりました (スレッドの CPU 時間)。AVX2 を使わない形は 520 ms です。CI の x64-gcc では、LC のケースの最大が、EPYC 7763 で前の形の 1411 ms (逆元は 1513 ms) から 410 ms (408 ms) になりました。AVX2 を使わない形は、EPYC 9V74 で前の形の 1240 ms から 555 ms です。

procon-judge の yosupo-dirichlet-convolution-and-prefix-sums と yosupo-dirichlet-inverse-and-prefix-sums ($T \le 10^4$、$N \le 10^{12}$) の提出が使っています。この形の型はほかにも `DirichletCumSum`、`CumSumDirichletSeries`、`DirichletQuotient` の名前が考えられます。