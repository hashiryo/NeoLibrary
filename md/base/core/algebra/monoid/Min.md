---
title: 最小と最大のモノイド (monoid::Min、monoid::Max)
documentation_of: ../../neo/base/core/algebra/monoid/Min.hpp
---

最小のモノイド `monoid::Min<T>` と最大のモノイド `monoid::Max<T>` の定義だけを置いています。どちらも値の型 `T`、単位元 `ti()`、演算 `op` を持ち、可換の印 (`commute`) と冪等の印 (`idempotent`、$\mathrm{op}(a, a) = a$) を名乗ります。

```cpp
template <class V> struct Min;  // ti は V の最大、op は小さい方
template <class V> struct Max;  // ti は V の最小、op は大きい方
```

`SegmentTree<monoid::Min<T>>` と `SegmentTree<monoid::Max<T>>` の速い木 (子を 16 個持つ木) は [segtree/Min](../../../ds/range/segtree/Min.md) にあります。速い木を使うにはそのヘッダを読んでください。この定義だけを読んで `SegmentTree<monoid::Min<T>>` と書くと、速い木のヘッダを読むよう static_assert で案内されます。定義だけが要る所 ([StaticRangeProduct](../../../ds/range/StaticRangeProduct.md) など) は、このヘッダを読みます。
