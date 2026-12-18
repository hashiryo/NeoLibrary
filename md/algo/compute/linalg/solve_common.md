---
title: 前進消去と後退代入の補助の核 (solve と inverse の共通の部品)
documentation_of: ../../neo/algo/compute/linalg/solve_common.hpp
---

[solve](solve.md) と [inverse](inverse.md) が使う、前進消去と後退代入の補助です。公開の名前ではありません。

```cpp
namespace solve_common_internal {
inline void block_update(unsigned long long* __restrict acc, const unsigned long long* __restrict X, const unsigned int* c, int ns, int wx, unsigned long long R);
template <class T> bool is_zero(const T& x);
template <template <class> class Elim, class Z> linalg_internal::hvec<unsigned long long> tri_solve(const Elim<Z>& e, const std::vector<int>& cols, int& wx);
}
```

`block_update` は `acc` の 8 行 (行の間隔 `wx`) に `X` の `ns` 行を足します。4 列ずつ 8 行分の和をレジスタに持ち、8 本足すごとに $2^{32}$ の位を $R$ に掛けて畳みます。`is_zero` は、浮動小数点数なら絶対値が $10^{-8}$ 以下を 0 とみなし、ほかの型は 0 との比較です。

`tri_solve` は、前進消去のあと要の列が作る上三角の行列 $T$ で $TX = Y$ を解きます。下から 8 行ずつの組にして、組より下の行の分は `block_update` で 8 行まとめて足し、組の中は下の行から順に `update_row` ([elim_row](elim_row.md)) で足します。要にした行と列の並び (`prow`、`pcol`、`pval`、`urow`) を見るだけなので、`Elim` は型をテンプレートで受けます。solve の `Elim` と、右半分の付け替えを持つ inverse の `Elim` の両方に使えます。

2 本のヘッダが同じ本文を持っていたので、ここに 1 つにまとめました。それぞれの内部の名前空間から `using solve_common_internal::block_update;`、`using solve_common_internal::is_zero;`、`using solve_common_internal::tri_solve;` で使います。
