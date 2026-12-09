---
title: 区間代入と区間の積のモノイド (monoid::AssignProd)
documentation_of: ../../neo/base/core/algebra/monoid/AssignProd.hpp
---

区間代入と区間の積のモノイド `monoid::AssignProd<M>` の定義だけを置いています。`M` は SegmentTree と同じモノイド (`T`、`ti`、`op`) で、可換でなくてよいです。作用 `E = T` は値の代入で、`mp(v, x, len)` は `x` を `len` 個並べた積です。

`SegmentTree<monoid::AssignProd<M>>` の速い木 (代入のたびに 2 乗を重ねて冪の表を作る二分木) は [segtree/AssignProd](../../../ds/range/segtree/AssignProd.md) にあります。速い木を使うにはそのヘッダを読んでください。この定義だけを読んで `SegmentTree<monoid::AssignProd<M>>` と書くと、速い木のヘッダを読むよう static_assert で案内されます。
