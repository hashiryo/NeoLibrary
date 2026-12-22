---
title: 部分分数分解 (分母が相異なる 1 次式の積)
documentation_of: ../../neo/base/core/poly/partial_fraction.hpp
---

分母が相異なる 1 次式 $1 - a_i x$ の積のとき、$f(x) / \prod_i (1 - a_i x)$ を $\sum_i c_i / (1 - a_i x)$ に分けます。

```cpp
template <class Conv = convolve_internal::Auto, class K>
std::vector<K> partial_fraction(const std::vector<K>& f, const std::vector<K>& a);
```

$n$ を `a` の長さとして、$\deg f < n$ ($f$ の長さは $n$ 以下)、$a_i$ は相異なり 0 でないことが前提です。`K` は体で、`ZMod` なら法は素数です。返すのは $c$ (長さ $n$) で、$c_i$ が $1 / (1 - a_i x)$ の係数です。手間は $O(M(n) \log n)$ で、NTT なら $O(n \log^2 n)$ です。

分母は $1 - a_i x$ の並びで受けます。母関数 $f(x) / \prod(1 - a_i x)$ の係数を $\sum_i c_i a_i^N$ で出したり、線形漸化式の特性根を分けたりする向きです。分母が $\prod_i (x - a_i)$ の形のときは、$x - a_i = -a_i (1 - x / a_i)$ なので、$f(x) / \prod(-a_i)$ と $b_i = 1 / a_i$ を渡して、返った $c'_i$ から $c_i = -c'_i a_i$ を作ると $\sum_i c_i / (x - a_i)$ になります。

## 中身

両辺に $\prod_j (1 - a_j x)$ を掛けて $x = 1 / a_i$ を代入すると

$$c_i = \frac{a_i^{n-1} f(1 / a_i)}{\prod_{j \ne i} (a_i - a_j)}$$

になります。$f$ を反転した多項式 $f^*$ ($f^*[j] = f[n - 1 - j]$) を使うと $a_i^{n-1} f(1 / a_i) = f^*(a_i)$ で、$\prod_{j \ne i} (a_i - a_j)$ は $g = \prod_j (x - a_j)$ の微分 $g'$ の $a_i$ での値です。$f^*$ と $g'$ の値は、[点の部分積木](point_tree.md)を 1 つだけ作り、その上で 2 回の多点評価をして求めます。$g$ は木の根の多項式です。点が相異なれば $g'(a_i) \ne 0$ なので、割り算はいつもできます。

一般の因数の積 (次数が 2 以上、または相異ならない 1 次式) は受けません。その形は、因数ごとの分子が多項式になり、拡張 gcd で分ける別の算法になります。

procon-judge の self-poly-partial-fraction ($n \le 8192$、17 ケース) に lib-neo.hpp が手元 (Apple M2 Max) の 17 ケースとも通りました。algo 時間の合計は 99 ms (参照実装の手書きは 1906 ms)、最大は $n = 8192$ の 9.9 ms (同じケースで参照実装は 799 ms) です。

乱択 8000 件 ($n \le 39$、$f$ の長さは 0 から $n$) で、分解した和を通分すると $f$ に戻り、素朴な式 $c_i = f^*(a_i) / g'(a_i)$ とも一致しました。$n$ が $2^{14}$ と $2^{15}$ でも、ASan と UBSan の回を含めて落ちないことを確かめています (素朴な式との比較は $2^{13}$ まで)。
