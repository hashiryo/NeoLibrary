---
title: オイラー変換 (MSET)
documentation_of: ../../neo/base/core/poly/euler_transform.hpp
---

$f_0 = 0$ の級数 $f$ から、$g = \exp \left( \sum_{k \ge 1} \frac{f(x^k)}{k} \right)$ を作ります。$g$ は「大きさ $j$ の部品が $f_j$ 種類あり、それを何個でも選ぶ」多重集合の母関数で、$g = \prod_j (1 - x^j)^{-f_j}$ と同じものです。

```cpp
template <class Conv, class K> std::vector<K> euler_transform(const std::vector<K>& f, int n);
template <class K, class Conv = convolve_internal::Auto> struct relaxed::RelaxedEulerTransform;
```

- `euler_transform<Conv>(f, n)`: $f$ の先頭 $n$ 項から $g$ の先頭 $n$ 項を作ります (オフライン)。$O(M(n))$。
- `relaxed::RelaxedEulerTransform<K, Conv>`: $f$ の係数を 1 つずつ受けて、$g$ の係数を次数の順に返します (オンライン)。`next(f_i)` が $g$ の $i$ 次の係数を返します。$O(n \log^2 n)$。

どちらも $f_0 = 0$ が要ります。$K$ は体で、`ZMod` なら法は素数です。$1/j$ を使うので、$n$ と、オンラインでは `next` を呼んだ回数は法より小さいことが要ります。核はテンプレート引数 `Conv` で受け、畳み込みの共通の口 (`convolve.hpp`) に渡します。

## 中身

$h_j = \left(\sum_{d \mid j} d f_d\right) / j$ と置くと $g = \exp h$ です。

- オフラインは、$d f_d$ を $d$ の倍数へ配って $\sum_{d \mid j} d f_d$ を作り、$1/j$ (1 回の逆元から作る階乗の表) を掛けてから `fps::exp` を 1 回取ります。
- オンラインは $g' = h' g$ の係数の式 $i g_i = \sum_{k < i} (k+1) h_{k+1} g_{i-1-k}$ を使います。$A_k = (k+1) h_{k+1} = \sum_{d \mid k+1} d f_d$ なので、$A$ と $g$ の両方オンラインの畳み込み (`relaxed::Convolution`) 1 本で係数が順に決まります。$A$ は $i$ が 2 の冪になるたびに、次の区間 ($i \le j < 2i$ の倍数) へ $d f_d$ を配って持ちます (足す回数の合計は $O(n \log n)$)。$1/i$ も 2 の冪の区間ごとに 1 回の逆元で作ります。

$g = \exp h$ の係数 $g_i$ は $f_0, \dots, f_i$ だけで決まるので、オンラインの `next` は $f$ を 1 つ受けるごとに 1 つ返せます。
