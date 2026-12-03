---
title: 多項式の前からの和
documentation_of: ../../neo/algo/compute/poly/polynomial_prefix_sum.hpp
---

多項式 $f$ の前からの和 $g(x) = \sum_{i=0}^{x-1} f(i)$ の係数を求めます。

```cpp
template <class Conv = convolve_internal::Auto, class K>
std::vector<K> polynomial_prefix_sum(const std::vector<K>& f);
```

`f` の係数 (長さ $d + 1$) を受け、$g(0) = 0$、$g(x) = \sum_{i<x} f(i)$ を満たす多項式 $g$ の係数 (長さ $d + 2$) を返します。和は $i = 0, 1, \dots, x - 1$ で、$g$ の次数は $f$ の次数より 1 つ上です。$f$ が空なら空を返します。$K$ は体で、`ZMod` なら法は素数であることが要ります。$1/(d+1)!$ を使うので、$d + 1$ は法より小さいことが要ります。時間は $O(M(d))$ で、$M$ は畳み込みの手間です。

## 中身

ベルヌーイ数 $B_j$ ($\frac{x}{e^x - 1} = \sum_j B_j \frac{x^j}{j!}$) を使います。$\sum_{i<x} i^j = j! \sum_{b=0}^{j} \frac{B_b}{b!} \cdot \frac{x^{j+1-b}}{(j+1-b)!}$ なので、$f(x) = \sum_j f_j x^j$ の前からの和の $k$ 次の係数は次の形です。

$$g_k = \sum_{j \ge k-1} f_j\, j!\, \frac{B_{j+1-k}}{(j+1-k)!} \quad (k \ge 1)$$

$a_j = f_j j!$ と、$B_j / j!$ を逆順に並べた列 $b_j$ の積 $c = a * b$ を取ると、$g_k = c_{d-1+k} / k!$ になります。ベルヌーイ数は `bernoulli_numbers` (`neo/algo/count/nt/bernoulli.hpp`) で、$1/(j+1)!$ の列の逆元から作ります。大きい畳み込みは、逆元の Newton と積の 2 回ぶんです。

procon-judge の yosupo-prefix-sum-of-polynomial ($N \le 524288$) で、写し (yosupo_409571.cpp、同じくベルヌーイ数との積を AVX2 の NTT で作る) と比べています。
