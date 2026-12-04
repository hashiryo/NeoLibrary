---
title: 分割数
documentation_of: ../../neo/algo/count/nt/partition_function.hpp
---

$p(k)$ を、$k$ を順序を区別せずに 1 以上の和に分ける分け方の数とします。母関数は $\prod_{j \ge 1} (1 - x^j)^{-1}$ です。

```cpp
template <class K, class Conv = convolve_internal::Auto> std::vector<K> partition_function(int n);
template <class K, class Conv = convolve_internal::Auto> struct relaxed::RelaxedPartitionFunction;
```

- `partition_function<K, Conv>(n)`: $p(0), p(1), \dots, p(n)$ の $n + 1$ 項 (オフライン)。$O(M(n))$。
- `relaxed::RelaxedPartitionFunction<K, Conv>`: $p(0), p(1), \dots$ を 1 つずつ返します (オンライン)。`next()` を $i$ 回呼んでいるとき (0 始まり)、$p(i)$ が返ります。$O(n \log^2 n)$。

核はテンプレート引数 `Conv` で受け、畳み込みの共通の口 (`convolve.hpp`) に渡します。$K$ は体で、`ZMod` なら法は素数です。$1/j$ を使うので、$n$ と、オンラインでは返した項の数は法より小さいことが要ります。

## 中身

オフラインは五角数定理を使います。$\prod_j (1 - x^j) = \sum_{j \ge 0} (-1)^j x^{j (3j \pm 1) / 2}$ なので、五角数の所だけ $1$ か $-1$ の列の逆元 (`fps::inv`) を 1 回取れば $p$ になります。

オンラインは「大きさ $j$ の部品が 1 種類」の多重集合なので、`relaxed::RelaxedEulerTransform` に $(0, 1, 1, \dots)$ を渡すだけです。
