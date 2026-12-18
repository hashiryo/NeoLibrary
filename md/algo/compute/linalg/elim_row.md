---
title: 掃き出しの行の更新の核 (線形代数の共通の部品)
documentation_of: ../../neo/algo/compute/linalg/elim_row.hpp
---

[det](det.md)、[inverse](inverse.md)、[matrix_rank](matrix_rank.md)、[pfaffian](pfaffian.md)、[solve](solve.md)、[characteristic_polynomial](characteristic_polynomial.md) が使う、遅らせた更新の 1 行の更新です。公開の名前ではありません。

```cpp
namespace elim_row_internal {
[[gnu::always_inline]] inline void update_row(unsigned long long* __restrict row, const unsigned long long* const* U, const unsigned int* f, int jb, int w, unsigned long long R);
}
```

$j \in [jb, w)$ で、`row[j]` に $\sum_{s<8} f[s] U[s][j]$ を 4 個ずつ足し、最後に $2^{32}$ の位を $R = 2^{32} \bmod M$ に掛けて畳みます。前提は $U[s][j] < M$、$f[s] < M$、`row[j]` $\lt 2^{62} + 2^{32}$ です。6 本のヘッダが同じ本文を持っていたので、ここに 1 つにまとめました。それぞれの内部の名前空間から `using elim_row_internal::update_row;` で使います。
