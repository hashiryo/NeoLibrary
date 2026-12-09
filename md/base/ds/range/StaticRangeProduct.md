---
title: 区間の積 (静的な列、法則で構造を選ぶ)
documentation_of: ../../neo/base/ds/range/StaticRangeProduct.hpp
---

静的な列について、区間の積を答えます。`M` が名乗った法則を見て、中の構造を選びます。列は作ったあと変えられません。

```cpp
template <class M> using StaticRangeProduct= static_range_product_internal::Product<M>;

std::vector<unsigned> a= {3, 1, 4, 1, 5};
StaticRangeProduct<monoid::Min<unsigned>> rm(a);
unsigned m= rm.prod(1, 4);  // min(1, 4, 1) = 1
```

`M` は `using T` と `static T op(T, T)` を持つ struct で渡します。`prod(l, r)` は $0 \le l < r \le N$ で使います。

選ぶ順は、具体的な型の特殊化、冪等の印、`commute` と `inv`、汎用です。

| `M` が名乗るもの | 選ばれる構造 | 要る法則 |
| --- | --- | --- |
| 32 bit の値の `monoid::Min` と `monoid::Max` | [RangeMin](RangeMin.md) | 最小 (順序を保つ写しを通す) |
| `using idempotent = void;` | [BlockSparseTable](BlockSparseTable.md) | 冪等 $\mathrm{op}(a, a) = a$ |
| `using commute = void;` と `inv(a)` | 接頭辞の積 | 可換群 |
| どれも名乗らない | [BlockDisjointSparseTable](BlockDisjointSparseTable.md) | 結合法則 |

- 冪等の印と可換群の両方を名乗る型は、冪等の道になります。`monoid::Min` と `monoid::Max` は両方を名乗りますが、32 bit の値なら具体的な型の特殊化が先に選ばれます。
- 32 bit の `monoid::Min<int>` などの符号付きの値は、符号の bit を反転した写しを作って RangeMin の unsigned の順序に直します。`monoid::Max<int>` はさらに下位 31 bit を反転して、最小に読み替えます。
- 群の道は、`M::T` が浮動小数点の型のときは外して汎用の道に回します。接頭辞の差を取ると桁が落ちるためです。
- 汎用の道は結合法則だけで使え、非可換でもかまいません。積の順序は元の列のままです。
- 中の構造を名指ししたいときは、[SparseTable](SparseTable.md) や [BlockSparseTable](BlockSparseTable.md) を直に使えます。`gcd` のような重い演算は、冪等でも SparseTable のほうが速いことがあります。

## 多重集合の問い

区間の $k$ 番目、値の範囲に入る個数と和は、[WaveletMatrix](WaveletMatrix.md) と [WaveletMatrixSum](WaveletMatrixSum.md) を直に使います。この型は区間の積だけを答えます。
