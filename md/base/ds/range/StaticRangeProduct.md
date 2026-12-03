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

## 多重集合の M

`monoid::Multiset<Value, Weight>` を渡すと、`prod` の代わりに `range(l, r)` が view を返します。`Weight` を省くと WaveletMatrix を、付けると WaveletMatrixSum を中で使います。

```cpp
std::vector<int> b= {3, 1, 4, 1, 5};
StaticRangeProduct<monoid::Multiset<int>> wm(b);
auto v= wm.range(1, 4);
int k= v.kth(2);         // 小さい方から 3 番目 (0 始まり)。{1, 4, 1} なら 4
int c= v.count(1);       // 1 に等しい個数。2
int under= v.count_less(4);  // 4 未満の個数。2
```

重みを付けた形では、列だけを渡すと値そのものを重みにします。

```cpp
StaticRangeProduct<monoid::Multiset<int, long long>> ws(b, w);
auto u= ws.range(l, r);
u.count_sum_le(x);  // pair<int, long long>。x 以下の個数と重みの和を 1 回の下りで
u.sum_le(x);        // x 以下の重みの和
u.count_less(x);    // x 未満の個数
u.kth(k);           // 小さい方から k 番目 (0 始まり)
```

- 重みなしの view の問いは `count_less`、`count_le`、`count`、`kth` です。重みつきは、これに `sum_less`、`sum_le`、`count_sum_less`、`count_sum_le` が加わります。
- view は `T` にも数にも暗黙に変わりません。`int x = v;` はコンパイルが止まります。
- view は構造への参照を持つので、構造より長くは持ちません。静的な構造なので、構造が生きている間は何度問いても同じ答えです。
- 多重集合の `M` に `prod` はありません。呼ぶと static_assert が `range(l, r)` を使うよう案内して止まります。

同じ束の yosupo の 5 問で測ると、この口を通した提出は、WaveletMatrix や RangeMin を直に呼ぶ提出と同じ速さでした (ケースごとの比の中央値が 0.995〜1.023)。`Min<int>` だけは、unsigned への写しを作る分だけ重くなります。
