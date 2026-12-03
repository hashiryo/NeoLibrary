---
title: ベルヌーイ数
documentation_of: ../../neo/algo/count/nt/bernoulli.hpp
---

$\frac{x}{e^x - 1} = \sum_{j \ge 0} B_j \frac{x^j}{j!}$ の係数 $B_0, \dots, B_n$ を求めます。

```cpp
template <class K, class Conv = convolve_internal::Auto>
std::vector<K> bernoulli_numbers(int n);
```

引数に係数の型が無いので、$K$ を先に書きます (`pow_table` と同じ並び)。核を選ぶときは `bernoulli_numbers<K, Conv>(n)` と書きます。

$B_0 = 1$、$B_1 = -\frac{1}{2}$ の流儀で、長さ $n + 1$ の列を返します。$K$ は体で、`ZMod` なら法は素数であることが要ります。$1/(n + 1)!$ を使うので、$n + 1$ は法より小さいことが要ります。時間は $O(M(n))$ で、$M$ は畳み込みの手間です。

## 中身

$\frac{x}{e^x - 1} = 1 \Big/ \sum_{j \ge 0} \frac{x^j}{(j+1)!}$ なので、$1/(j+1)!$ を並べた列の逆元 (`fps::inv`) を 1 回取るだけで求まります。$1/(n+1)!$ は 1 回の逆元から下向きに掛けて作ります。`polynomial_prefix_sum` (多項式の前からの和) が使います。
