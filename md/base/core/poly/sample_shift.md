---
title: 標本点のずらし
documentation_of: ../../neo/base/core/poly/sample_shift.hpp
---

連続する点での値から、別の連続する点での値を求めます。係数から連続する点での値を出す向きと、その値から係数に戻す補間も同じヘッダにあります。

```cpp
template <class Conv, class K>
std::vector<K> sample_points_shift(const std::vector<K>& y, K c, int m);
template <class Conv, class K>
std::vector<K> sample_points_eval(const std::vector<K>& f, int n);
template <class Conv, class K>
std::vector<K> sample_points_interpolate(const std::vector<K>& y);
```

- `sample_points_shift<Conv>(y, c, m)`: $y_i = f(i)$ ($0 \le i < n$、$f$ は $n - 1$ 次以下) から $f(c), f(c+1), \ldots, f(c+m-1)$ の $m$ 個。手間は $O(M(n + m))$。
- `sample_points_eval<Conv>(f, n)`: $f$ ($n - 1$ 次以下) の係数から $f(0), f(1), \ldots, f(n-1)$ の $n$ 個。手間は $O(M(n) \log n)$。
- `sample_points_interpolate<Conv>(y)`: $y_i = f(i)$ ($0 \le i < n$) の $n$ 個から、$n - 1$ 次以下の $f$ の係数。手間は $O(M(n) \log n)$。

$M$ は畳み込みの手間です。`K` は体で、`ZMod` なら法は素数です。階乗の逆元を使うので、$n$ は法より小さいことが要ります。

核はテンプレート引数 `Conv` で受け、畳み込みの共通の口の `convolve_range` に渡します。省くと、include した核のうち `K` を受け持つ既定の核になります。

## 中身 (標本点のずらし)

ラグランジュの形 $f(x) = P(x) \sum_i a_i / (x - i)$ ($P(x) = \prod_j (x - j)$、$a_i = y_i (-1)^{n-1-i} / (i! (n-1-i)!)$) を使います。$a$ と $1/(c-n+1+k)$ の畳み込みで $\sum_i a_i/(c+j-i)$ を 1 回にまとめ、$P(c+j)$ は $v_k = c-(n-1)+k$ の窓の積で作ります。

$c+j$ が標本点に重なると $P(c+j) = 0$ になり、割り算が壊れます。その窓は $f(c+j) = y_i$ をそのまま返します。$v_k$ の 0 は 1 に置き換えておき、逆数は列ごとの割り算 (`div_each`) でまとめて作ります。窓の積は、次の窓で $v_{j+n}$ を掛けて $v_j$ の逆数を掛ける漸化式で作ります。

## 中身 (評価と補間)

階乗の冪の基底 $x^{(k)} = x (x-1) \cdots (x-k+1)$ を経由します。$f = \sum_k c_k x^{(k)}$ のとき $x^{(k)}$ は $j \ge k$ で $j! / (j-k)!$、$j < k$ で 0 になるので、

$$f(j) = j! \sum_{k \le j} \frac{c_k}{(j-k)!}$$

です。値の列と階乗の冪の基底の係数の行き来は、$1/(k!)$ との畳み込み 1 回で済みます。補間の向きは、$u_j = y_j / j!$ に $e^{-x}$ (畳み込みの逆元) を掛けます。

単項式の基底との行き来は、点を $0, 1, \ldots, n-1$ とした `newton_basis.hpp` の 2 つの変換です。単項式から Newton 基底へは `monomial_to_newton`、Newton 基底から単項式へは `newton_to_monomial` を使います。どちらも分割統治で、8 点以下の区間は Horner の形で直接作ります。
