---
title: 区間加算と区間和のモノイド (monoid::AddSum)
documentation_of: ../../neo/base/core/algebra/monoid/AddSum.hpp
---

区間加算と区間和のモノイド `monoid::AddSum<T>` の定義だけを置いています。作用は加算で、`E = T`、`mp(v, x, len)` は `v += x * len`、`cp` は足し合わせです。可換の印 (`commute`) を名乗ります。

`SegmentTree<monoid::AddSum<T>>` の速い木 (差分の配列を 2 本持つ接頭辞和の木) は [segtree/AddSum](../../../ds/range/segtree/AddSum.md) にあります。速い木を使うにはそのヘッダを読んでください。この定義だけを読んで `SegmentTree<monoid::AddSum<T>>` と書くと、速い木のヘッダを読むよう static_assert で案内されます。
