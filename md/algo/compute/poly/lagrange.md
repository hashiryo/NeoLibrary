---
title: 多項式の補間
documentation_of: ../../neo/algo/compute/poly/lagrange.hpp
---

連続する点の値からの 1 点の値、任意の点からの係数、多項式と指数の積の和を求めます。

```cpp
template <class K> K lagrange::interpolate_iota(const std::vector<K>& y, unsigned long long x);
template <class K> std::vector<K> lagrange::interpolate(const std::vector<K>& x, const std::vector<K>& y);
template <class K> K lagrange::sum_exp_poly(const std::vector<K>& y, K r, unsigned long long n);
template <class K> K lagrange::sum_exp_poly_limit(const std::vector<K>& y, K r);
```

- `lagrange::interpolate_iota(y, x)` は、$y_i = f(i)$ ($0 \le i < n$) を満たす $n - 1$ 次以下の $f$ の $f(x)$ を $O(n)$ で返します。今の Library の `sample_points_shift` にあたります。
- `lagrange::interpolate(x, y)` は、点 $(x_i, y_i)$ を通る $n - 1$ 次以下の多項式の係数を $O(n^2)$ で返します。$x_i$ は相異なることが要ります。
- `lagrange::sum_exp_poly(y, r, n)` は $\sum_{i=0}^{n-1} r^i f(i)$ を $O(d)$ で返します。$f$ は $y_i = f(i)$ ($0 \le i \le d$) を満たす $d$ 次以下の多項式で、$0^0 = 1$ とします。
- `lagrange::sum_exp_poly_limit(y, r)` は $\sum_{i=0}^{\infty} r^i f(i)$ ($r \ne 1$) です。和は分母が $(1 - r)^{d+1}$ の有理式として定めます。

`K` は体で、`ZMod` なら法は素数であることが要ります。べき乗和 $\sum_{i<n} i^d$ は、`pow_table<K>(d, d)` (`neo/base/core/nt/pow_table.hpp`) を $r = 1$ で `sum_exp_poly` に渡せば求まります。

## 中身

`lagrange::interpolate_iota` は、ラグランジュの基底 $L_k(x) = \prod_{j \ne k} (x - j)/(k - j)$ で $f(x) = \sum_k y_k L_k(x)$ を求めます。$d = n - 1$ として、隣どうしの比は次の形です。

$$\frac{L_k(x)}{L_{k-1}(x)} = \frac{p_k}{q_k}, \quad p_k = -(d-k+1)(x-k+1), \quad q_k = k(x-k)$$

`ZMod` (法は奇数) では、$a_k = a_{k-1} p_k$ と $t_k = t_{k-1} q_k + y_k a_k$ を $a_0 = 1$、$t_0 = y_0$ から進めます。分母をそのつど和に掛けておくので、逆元は最後の $f(x) = (-1)^d t_d / (d!)^2$ の 1 回で済みます。$x$ が $0$ から $d$ のどれかになっても、この式はそのまま成り立ちます。

列は 8 つの区間に分け、AVX2 の 8 レーンに 1 区間ずつ載せて同時に進めます。区間ごとの和は、前の区間の $a$ と、自分の区間の $q_k$ の総積を掛けてつなぎます。$p_k$ と $q_k$ は $k$ の 2 次式なので、差分を足して進めます。作業の配列は使いません。

`interpolate` は $f = \sum_i w_i P(X)/(X - x_i)$ ($P = \prod_j (X - x_j)$、$w_i = y_i / P'(x_i)$) です。`ZMod` (法は 2 より大きい素数) では、$P/(X - x_i)$ の $k$ 次の係数が $\sum_{t>k} P_t x_i^{t-k-1}$ であることを使います。$s_m = \sum_i w_i x_i^m$ とすると、$f_k = \sum_m P_{k+1+m} s_m$ です。$P$ は Shoup の方法で 8 個ずつ作り、$P'(x_i)$ と $s_m$ は点を 8 個ずつレーンに載せた Montgomery の積 (4 組を並べて待ちを隠す) で求めます。$f$ は、逆に並べた $P$ と $s$ の畳み込みの下半分を `convolve_naive` の核で求めます。ほかの型は、点ごとに組立除法で $P/(X - x_i)$ を作って足します。

`sum_exp_poly` は、$S(x) = \sum_{i<x} r^i f(i)$ が $c + r^x g(x)$ ($g$ は $d$ 次以下) と書けることを使います (min_25 の方法)。$g$ の $d + 1$ 階差分が 0 なので、$c$ は次の式で求まります。

$$c = \frac{r^{d+1}}{(1 - r)^{d+1}} \sum_k \binom{d+1}{k} (-1)^{d+1-k} r^{-k} S(k)$$

そのあと $g(k) = (S(k) - c) r^{-k}$ ($0 \le k \le d$) から $g(n)$ を補間します。`ZMod` では、$s_k = S(k) r^{-k}$ が $s_k = (s_{k-1} + y_{k-1}) / r$ で進むことを使い、$c$ の和と $g(n)$ の補間を、$y$ を 1 回なめる間に `interpolate_iota` と同じ形で求めます。区間の始まりの $s$ は前の区間が終わるまで分からないので、区間の中では 0 から始め、始まりの $s$ に掛かる係数の和を別に持って、つなぐときに足します。

procon-judge の yosupo-sum-of-exponential-times-polynomial と -limit では、$d \le 10^7$ の `pow_table` と `sum_exp_poly` を測ります。係数の補間は procon-judge の self-poly-interpolation (5000 点以下) で書き比べた interp_ps の写しで、Xeon 6975P-C で 16.75 ms (組立除法の参照実装は 197.95 ms) でした。
