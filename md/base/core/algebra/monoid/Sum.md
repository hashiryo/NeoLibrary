---
title: 和のモノイド (monoid::Sum)
documentation_of: ../../neo/base/core/algebra/monoid/Sum.hpp
---

和のモノイド `monoid::Sum<T>` の定義だけを置いています。値の型 `T`、単位元 `T()`、演算 `a + b` を持ち、可換の印 (`commute`) を名乗ります。

`SegmentTree<monoid::Sum<T>>` の速い木 (8 個ずつ広げた接頭辞和の木) は [segtree/Sum](../../../ds/range/segtree/Sum.md) にあります。速い木を使うにはそのヘッダを読んでください。この定義だけを読んで `SegmentTree<monoid::Sum<T>>` と書くと、速い木のヘッダを読むよう static_assert で案内されます。

`PointSegmentTree2D<monoid::Sum<W>>` は、`W` が加減のできる型で浮動小数でなく、座標の型が整数なら、[PointAddRectangleSum](../../../ds/2d/PointAddRectangleSum.md) と同じ和に特化した速い形に切り替わります。
