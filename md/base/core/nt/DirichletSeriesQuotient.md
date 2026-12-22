---
title: 商の列の上の Dirichlet 級数
documentation_of: ../../neo/base/core/nt/DirichletSeriesQuotient.hpp
---

Dirichlet 級数を、商の列 $Q_N = \{\lfloor N/x \rfloor\}$ の上の累積和だけで持つ型です。$f$ の値は $i \le K = \lfloor\sqrt N\rfloor$ だけ差分で戻せるので、[CumSumQuotient](quotient.md) と同じ並び ($F(n)$ を $n \le K$ は `X[n]`、$n > K$ は `X[K + N/n]`) に置きます。

```cpp
template <class T> struct DirichletSeriesQuotient {
 CumSumQuotient<T> c;  // F on Q_N
 explicit DirichletSeriesQuotient(unsigned long long N);
 explicit DirichletSeriesQuotient(const CumSumQuotient<T>& c);
 T sum(unsigned long long n) const;  // F(n)、n は Q_N の要素
 T sum() const;                      // F(N)
 DirichletSeriesQuotient operator*(const DirichletSeriesQuotient& r) const;  // 畳み込み h = f * g
 DirichletSeriesQuotient inv() const;                                        // Dirichlet 逆元 (f(1) != 0)
};
```

[DirichletSeries](DirichletSeries.md) との違いは、$\sqrt N$ より下の値をすべて持たず、$Q_N$ の上だけで計算することです。`DirichletSeries` の関数のコンストラクタは $1 \le i \le K$ ($K$ は $\sqrt N$ より大きい) の全部で $f$ を呼ぶので、$Q_N$ の上の累積和だけを与える Library Checker の `dirichlet_convolution_and_prefix_sums` のような問題には使えません。ここでは $K = \lfloor\sqrt N\rfloor$ として、$Q_N$ の要素だけを持ちます。

**畳み込みは $O(N^{2/3})$。** $F$、$G$ から $f$、$g$ の $i \le K$ の値を差分で戻し、$ij \le K$ の組は約数の上で畳みます。$ij > K$ の組は $d = \lfloor N/(ij)\rfloor$ ごとの桶に配ります ($x = \lfloor N/d\rfloor$ の答えは下から $d$ までの桶の和になります)。$i \le \sqrt[3]{N}$ で $j \le \sqrt{N/i}$ の組は桶に入れずに残し、商の列を大きいほうから双曲線の方法 ($i \le \sqrt x$ の和と $j \le \sqrt x$ の和から $\sqrt x$ の重なりを引く) で数えます。桶に入れた組と双曲線の重なりは、端の補正で引きます。

**積の和は `unsigned __int128` に溜めて、最後に 1 回だけ還元します。** $T$ が `ZMod` のときは、$X$ の値をあらかじめ `val()` で `unsigned` に写しておき、積を `unsigned __int128` に足し込みます。法 $M < 2^{30}$ なので 2 つの積の和は $2^{61}$ 未満で、項ごとの還元も桁あふれの判定も要りません。$T$ が `long long` などのときは $T$ のまま和を取り、口は変わりません。

**逆元も同じ形。** $g(i) = -\frac{1}{f(1)}\sum_{j \ge 2} f(j) g(i/j)$ を $i \le K$ の昇順に (約数を倍数へ配って) 求め、$x = \lfloor N/d\rfloor$ では $g(x) = -\frac{1}{f(1)}(\sum_{ij \le x} f(i)g(j) + f(1)g(x))$ を同じ双曲線の方法で解きます。

procon-judge の yosupo-dirichlet-convolution-and-prefix-sums と yosupo-dirichlet-inverse-and-prefix-sums ($T \le 10^4$、$N \le 10^{12}$) の提出が使っています。この形の型はほかにも `DirichletCumSum`、`CumSumDirichletSeries`、`DirichletQuotient` の名前が考えられます。