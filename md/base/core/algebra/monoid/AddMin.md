---
title: 区間加算と区間最小・最大のモノイド (monoid::AddMin、monoid::AddMax)
documentation_of: ../../neo/base/core/algebra/monoid/AddMin.hpp
---

区間加算と区間最小のモノイド `monoid::AddMin<T>`、区間加算と区間最大のモノイド `monoid::AddMax<T>` の定義だけを置いています。作用は加算で、`E = T`、`mp` は値に足し、`cp` は足し合わせです。どちらも可換の印 (`commute`) を名乗ります。

`SegmentTree<monoid::AddMin<T>>` と `SegmentTree<monoid::AddMax<T>>` の速い木 (子を 16 個持ち、作用を配らない木) は [segtree/AddMin](../../../ds/range/segtree/AddMin.md) にあります。速い木を使うにはそのヘッダを読んでください。この定義だけを読んで `SegmentTree<monoid::AddMin<T>>` と書くと、速い木のヘッダを読むよう static_assert で案内されます。
