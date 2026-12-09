---
title: 1 次関数の合成のモノイド (monoid::Composite)
documentation_of: ../../neo/base/core/algebra/monoid/Composite.hpp
---

1 次関数の合成のモノイド `monoid::Composite<Z>` の定義だけを置いています。値 `{a, b}` は `x -> a x + b` で、`op(f, g)` は `f` を先に、`g` をあとに当てた関数です。速い木は持たず、`SegmentTree` は二分木の汎用の形で受けるので、[segtree/Composite](../../../ds/range/segtree/Composite.md) はこのヘッダを読むだけです。
