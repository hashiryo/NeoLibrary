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

merge sort 木です。x を座標圧縮してセグメント木の葉に載せ、各節はその x の範囲に入る点を (y, 点の番号) の順に持ちます。節ごとに、その並びの上にモノイドのセグメント木を置きます。問いを降りるときは、親の並びの位置を子の位置へ写す表 (先頭から何個が左の子由来か) を使うので、節ごとの二分探索が要らず、二分探索は根の 2 回だけです。

procon-judge の yuki 1600 (長方形の最小)、yuki 1625 (点の最大更新と長方形の最大)、hackerrank grid-xor-query (長方形の XOR) で、今の Library の SegmentTree_2D とほぼ並びます (x64 で 5〜13 % 負け、arm の 1625 では勝ち)。KD 木より 2〜4 倍速いです。
