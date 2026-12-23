---
title: 等比数列の上の多点評価と補間
documentation_of: ../../neo/base/core/poly/geometric.hpp
---

$f(x) = \sum c_i x^i$ の $f(a r^i)$ の列と、その逆 (補間) を求めます。

```cpp
template <class Conv, class K>
std::vector<K> multipoint_eval_geometric(const std::vector<K>& c, K a, K r, int m);
template <class Conv, class K>
std::vector<K> interpolate_geometric(const std::vector<K>& y, K a, K r);
```

- `multipoint_eval_geometric<Conv>(c, a, r, m)`: $f(a r^i)$ を $i < m$ で。手間は $O(M(n + m))$。
- `interpolate_geometric<Conv>(y, a, r)`: $f(a r^i) = y_i$ となる $n - 1$ 次以下の $f$ の係数。手間は $O(M(n))$。
- 点は相異なることが要ります ($r = 0$ のときは $n \le 2$、$r = 1$ のときは $n = 1$ だけが許されます)。
- 核はテンプレート引数 `Conv` で受け、畳み込みの共通の口に渡します。省くと既定の核になります。

## 中身

評価は chirp-z です。$r^{ij} = r^{(i+j)(i+j-1)/2 - i(i-1)/2 - j(j-1)/2}$ を使うと、指数が整数のままで 1 回の畳み込みになります。$r$ の平方根は要りません。$a$ は先に $f$ の係数へ掛けて 1 に帰着します。答えは `middle_product` で取るので、全体の積 (2n + m 項) より変換が短く済みます。

補間は Lagrange を等比の窓で書きます。$\prod_j (X - r^j)$ の係数は q-二項定理で $O(n)$ で作れます。分母 $\prod_{j \ne i}(r^i - r^j)$ も $1 - r^k$ の前後の積で $O(n)$ です。あとは $\sum_i y_i P(X)/(X - r^i)$ を `middle_product` と 1 回の畳み込みでまとめます。

$r^n = 1$ のときは $S_n = 0$ になります。$\prod (1 - r^i X)$ の $X^n$ を落とした多項式として扱えば、そのまま通ります (yosupo の `pow_rN_equal_1` のケース)。

累乗の列 $r^t$、$r^{t(t-1)/2}$ と、$1 - r^k$ の前後の積は、4 本の独立な漸化式で作ります。掛け算の依存の鎖が短くなり、手元 (M2、ほかの処理の負荷あり) の $n = 2^{19}$ で、補間が 58 ms から 45 ms、評価が 32 ms から 25 ms になりました。

procon-judge の yosupo-multipoint-evaluation-on-geometric-sequence ($NM \le 524288$) と yosupo-polynomial-interpolation-on-geometric-sequence ($N \le 524288$) で測りました。Xeon 6975P-C の x64-gcc (run 46172008852) の合計は 500.6 ms と 552.2 ms です。
