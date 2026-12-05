---
title: 2 次元のセグメント木 (長方形の積)
documentation_of: ../../neo/base/ds/2d/SegTree2D.hpp
---

2 次元の点の集合について、長方形 `[l, r) × [d, u)` に入る点の値のモノイドの積を答えます。点の値は書き換えたり、モノイドで足したりできます。

```cpp
template <class M, class T = typename M::T> class SegTree2D;
SegTree2D(const std::vector<int>& x, const std::vector<int>& y, const std::vector<T>& v);  // 点 (x[i], y[i]) に値 v[i]
int size() const;
void set(int i, T v);   // 点 i の (x, y) の値を v にする
void mul(int i, T v);   // op(今の値, v) にする
T prod(int l, int d, int r, int u) const;  // [l, r) × [d, u) の積。空なら ti()
```

モノイドは構造体 `M` で渡します (`using T`、`static T ti()`、`static T op`)。`op` は可換とします。同じ (x, y) の点が複数あっても、それぞれが別の点として残ります (値はまとまりません)。計算量は、構築が $O(N \log N)$、1 点の更新と長方形の積が $O(\log^2 N)$ です。

今の Library の `SegmentTree_2D` から移すときは 3 点が違います。座標は `int` だけで、点の座標は構築のときに `std::vector<int>` で渡します。`set` と `mul` は座標ではなく点の番号を受け、`get` はありません。`prod` の引数の順は今の Library と違います。

```cpp
prod(x_lo, y_lo, x_hi, y_hi);  // Neo の SegTree2D
prod(x_lo, x_hi, y_lo, y_hi);  // 今の Library の SegmentTree_2D
```

## 中身

merge sort 木です。x を座標圧縮してセグメント木の葉に載せ、各節はその x の範囲に入る点を y の順に持ちます。節ごとに、その並びの上にモノイドのセグメント木を置きます。問いを降りるときは、親の並びの位置を子の位置へ写す表 (先頭から何個が左の子由来か) を使うので、節ごとの二分探索が要らず、二分探索は根の 2 回だけです。

節の並びは、全点を y の順に並べた 1 本の列を節ごとに切り出したものです。点の番号から各節の並びの位置へは、構築のときに作る表で直接引きます。根の y の並びは検索用に `int` で別に持ち、点ごとの (y, 番号) を全段に写した列は持ちません。

procon-judge の aoj 2842 (長方形の和) と joisc 2019 examination (右上の数え上げ) の大きいケースで、今の Library の SegmentTree_2D と並ぶか少し速いです。手元 (Apple M2 Max) で今の Library と交互に 3 回ずつ測った最小では、aoj の大きい 8 ケースの合計が 858.7 対 900.7 ms、joisc の大きい 11 ケースが 2124.9 対 2119.6 ms です。yuki 1625 (点の最大更新と長方形の最大) の 20 ケースは 3219.8 対 3368.6 ms です。KD 木より 2〜4 倍速いです。
