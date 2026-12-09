---
title: 区間代入のモノイド (monoid::AssignSum、monoid::AssignMin、monoid::AssignMax)
documentation_of: ../../neo/base/core/algebra/monoid/assign.hpp
---

区間代入の作用を持つ `monoid::AssignSum<T>`、`monoid::AssignMin<T>`、`monoid::AssignMax<T>` の定義だけを置いています。作用は値の代入で、`E = T`、`cp` は代入です。どれも可換の印 (`commute`) を名乗り、最小と最大は冪等の印 (`idempotent`) も名乗ります。

`SegmentTree<monoid::AssignSum<T>>` などの速い木 (子を 16 個持つ遅延セグ木) は [segtree/assign](../../../ds/range/segtree/assign.md) にあります。速い木を使うにはそのヘッダを読んでください。この定義だけを読んで `SegmentTree<monoid::AssignSum<T>>` と書くと、速い木のヘッダを読むよう static_assert で案内されます。
