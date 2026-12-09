---
title: 区間 chmin・chmax・加算と区間和のモノイド (monoid::ChminChmaxAddSum)
documentation_of: ../../neo/base/core/algebra/monoid/ChminChmaxAddSum.hpp
---

区間 chmin、区間 chmax、区間加算と、区間の和、最大、最小のモノイド `monoid::ChminChmaxAddSum<V>` (Segment Tree Beats) の定義だけを置いています。値は `{sum, max, min}`、作用は `{lb, ub, add}` で、`x -> min(max(x, lb), ub) + add` です。可換の印 (`commute`) を名乗ります。

`SegmentTree<monoid::ChminChmaxAddSum<V>>` の速い木 (Beats) は [segtree/ChminChmaxAddSum](../../../ds/range/segtree/ChminChmaxAddSum.md) にあります。速い木を使うにはそのヘッダを読んでください。この定義だけを読んで `SegmentTree<monoid::ChminChmaxAddSum<V>>` と書くと、速い木のヘッダを読むよう static_assert で案内されます。
