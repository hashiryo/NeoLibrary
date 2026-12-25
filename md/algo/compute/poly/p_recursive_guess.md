---
title: 多項式係数の線形漸化式の当てはめ
documentation_of: ../../neo/algo/compute/poly/p_recursive_guess.hpp
---

数列の初めの項 $a$ から、多項式係数の線形漸化式 $\sum_{i=0}^{d} p_i(n) a_{n+i} = 0$ ($n \ge 0$、$\deg p_i \le e$) を当てはめます。返す `p` は、第 N 項を求める [p_recursive](p_recursive.md) の `nth` にそのまま渡せる形です。

```cpp
namespace p_recursive {
template <class K> std::optional<std::vector<std::vector<K>>> guess(const std::vector<K>& a, int d, int e);  // p[i][j] は p_i の n^j の係数
}
```

未知数は $p_i$ の係数の $K = (d+1)(e+1)$ 個で、$n = 0, \dots, |a| - d - 1$ の式を立てて [kernel](../linalg/solve.md) で核を求めます ($O(|a| K^2)$)。核の基底のうち $p_d$ が 0 でない最初のものを返し、どの基底でも $p_d$ が 0 なら `std::nullopt` を返します (そのときは、どの解でも $p_d$ は 0 です)。$d < 1$、$e < 0$、$|a| \le d$ のときも `std::nullopt` を返します。`K` は体です。

式の数が未知数より少ないと、たまたま成り立つ解を返すことがあります。目安は $|a| \ge d + K + $ 数個です。当てはめた式が $a$ の外でも成り立つかと、$p_d(n)$ が使う範囲で 0 にならないかは、使う側で確かめてください。

```cpp
using Z = ZMod<998244353>;
std::vector<Z> head = /* 初めの 12 項 */;
auto p = p_recursive::guess(head, 2, 1);                  // 2 階、係数は 1 次まで
Z a = p_recursive::nth<Ntt>(*p, {head[0], head[1]}, N);  // 第 N 項を √N 近くの手間で
```

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) (CC0-1.0) の `Math/Polynomial_Recurrence_Fit.cpp` の `fit_polynomial_recurrence` と同じ働きを、NeoLibrary の `kernel` で書いたものです (コードは写していません)。

AtCoder ABC222 H ($(1+3x+x^2)^{2N}$ の係数) では、手元 (M2) で、初めの 12 項から当てはめて `nth` で求める提出が 13 ms でした。疎な冪級数の冪で $O(N)$ で求める前の提出は 133 ms、sirkit の写し (当てはめと線形の漸化式) は 15 ms でした。
