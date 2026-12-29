---
title: 2 次元の Fenwick 木
documentation_of: ../../neo/base/ds/2d/Fenwick2D.hpp
---

$h$ 行 $w$ 列の格子で、1 点の加算と長方形の和を $O(\log h \log w)$ で行います。

```cpp
template <class W> class Fenwick2D {
  Fenwick2D(int h, int w);                    // 全部 0
  Fenwick2D(int h, int w, std::vector<W> a);  // 行を連ねた h w 個の列から O(h w) で作る
  void add(int i, int j, const W& x);         // (i, j) に x を足す
  void set(int i, int j, W x);
  W get(int i, int j) const;
  W sum(int top, int left, int bottom, int right) const;  // [top, bottom) × [left, right) の和
  W sum(int bottom, int right) const;                     // [0, bottom) × [0, right) の和
  int height() const, width() const;
};
```

`W` は、既定の構築が 0 になり、`+=` と `-=` を持つ型です。整数や `ZMod` のほか、いくつかの和を 1 つの構造体にまとめて渡せます。

```cpp
Fenwick2D<long long> fw(3, 4);
fw.add(0, 1, 5);
fw.add(2, 3, 7);
fw.sum(0, 1, 3, 3);  // 5 (列 1 と 2 の和)
fw.sum(3, 4);        // 12
```

## 使い分け

格子の全部のマスを配列に持つので、$h w$ が $10^7$ くらいまでの密な格子に使います。

- 点の座標が大きいか、使うマスが少なく、点を全部先に渡せるなら [PointAddRectangleSum](PointAddRectangleSum.md)
- 和でなく最大値のように逆元の無い演算なら、密な格子は [GridSegmentTree2D](GridSegmentTree2D.md)、点を先に渡せるなら [PointSegmentTree2D](PointSegmentTree2D.md)
- 加算が無いなら、累積和か [RectangleSum](RectangleSum.md)

## 速さ

procon-judge の aoj-2842 (最大 2000 行 2000 列の格子で、1 点の更新と長方形の数え上げ) の、x64-gcc (Xeon 8573C) の計測区間の値です。

| 部品 | 最大 | 合計 |
| --- | --- | --- |
| `Fenwick2D` | 48.9 ms | 684 ms |
| 今の Library の BinaryIndexedTree_2D (4 つの隅の接頭辞の和) | 138.4 ms | 1752 ms |
| [PointAddRectangleSum](PointAddRectangleSum.md) | 218.5 ms | 1705 ms |
| [PointSegmentTree2D](PointSegmentTree2D.md) | 355.8 ms | 3002 ms |

## 中身

行の方向と列の方向の両方を Fenwick 木にします。区間 `[l, r)` の和は、$r$ から下の bit を落としながら足し、$l$ から落としながら引きます。2 つの番号がそろった所から先は打ち消し合うので見ません。4 つの隅の接頭辞の和から求めるより触る節が少なく、1 マスの値なら数か所で済みます。
