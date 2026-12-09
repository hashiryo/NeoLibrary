---
title: 1 次関数のモノイド (monoid::AffineSum、monoid::Affine)
documentation_of: ../../neo/base/core/algebra/monoid/Affine.hpp
---

区間の 1 次関数と区間和の `monoid::AffineSum<Z>` (遅延) と、区間の 1 次関数と 1 点取得の `monoid::Affine<Z>` (双対) の定義だけを置いています。作用 `E = std::array<Z, 2>` は `x -> b x + c` で、`cp` は合成です。`AffineSum` は可換の印 (`commute`) を名乗ります。

`SegmentTree<monoid::AffineSum<ZMod<MOD>>>` と `SegmentTree<monoid::Affine<ZMod<MOD>>>` の速い木 (子を 16 個持つ木) は [segtree/Affine](../../../ds/range/segtree/Affine.md) にあります。速い木を使うにはそのヘッダを読んでください。この定義だけを読んで `SegmentTree<monoid::AffineSum<Z>>` と書くと、速い木のヘッダを読むよう static_assert で案内されます。
