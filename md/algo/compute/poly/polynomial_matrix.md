---
title: 多項式行列の積 (等差数列の上)
documentation_of: ../../neo/algo/compute/poly/polynomial_matrix.hpp
---

多項式を成分に持つ $d \times d$ の行列 $M$ について、$M(k-1) M(k-2) \cdots M(0)$ ($M$ の $i$ での値を $i = k-1, \dots, 0$ の順に掛けた行列。列ベクトルには $M(0)$ から昇順に掛けるのと同じです) を求めます。

```cpp
template <class Conv, class K>
std::vector<std::vector<K>> polynomial_matrix_prod(const std::vector<std::vector<std::vector<K>>>& m, unsigned long long k);
```

`m[i][j]` が $M$ の $(i, j)$ 成分の係数の列で、次数は成分ごとに違ってかまいません (空なら 0 の多項式)。戻り値は $d \times d$ の `K` の値の行列です。$k = 0$ なら単位行列を返します。

$v = \Theta(\sqrt{k / \deg})$ ($\deg$ は成分の次数の最大、0 なら 1) として、$O(d^2 M(\deg v) + d^3 \deg v)$ です。$M$ は畳み込みの手間です。標本点の数 $\deg v + 1$ は法より小さいことが要ります。$k$ は法より小さいことを想定しています (法以上では $v$ が法に近くなります)。

核はテンプレート引数 `Conv` で受け、標本点のずらし (`sample_shift.hpp`) に渡します。$K$ は体で、`ZMod` なら法は素数です。

## 中身

$F_t(X) = M(X + t - 1) M(X + t - 2) \cdots M(X)$ と置きます。$F_t$ の成分は $X$ について $\deg t$ 次以下なので、$F_t$ を係数で持たず、等差数列 $X = v j$ ($j = 0, \dots, \deg t$) の上の値で持ちます。

1. 最初は $F_1(vj) = M(vj)$ を $j = 0, \dots, \deg$ で作ります。
2. $t \to 2t$ は、$F_{2t}(X) = F_t(X + t) F_t(X)$ を使います。$F_t(vj)$ の標本値を $t$ だけずらした $F_t(vj + t)$ と $F_t(vj)$ を掛けて $F_{2t}(vj)$ にします。$F_{2t}$ の残りの半分 $F_{2t}(v (\deg t + 1 + i))$ も同じずらしで作って後ろに足します。
3. $t = v$ まで倍にしたら、$F_v(vj)$ を $j$ の小さいほうから順に左に掛けます。$k$ を超える端数は $M(i)$ を直接評価して左に掛けます。
