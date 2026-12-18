---
title: 1 次関数の合成のモノイド (monoid::Composite)
documentation_of: ../../neo/base/core/algebra/monoid/Composite.hpp
---

1 次関数の合成のモノイド `monoid::Composite<Z>` の定義だけを置いています。値 `{a, b}` は `x -> a x + b` で、`op(f, g)` は `f` を先に、`g` をあとに当てた関数です。`eval(f, x)` は $f(x) = a x + b$ を返します。`op` が先に当てるほうから並ぶので、`eval(op(f, g), x) = eval(g, eval(f, x))` が成り立ちます。速い木は持たず、`SegmentTree` は二分木の汎用の形で受けるので、[segtree/Composite](../../../ds/range/segtree/Composite.md) はこのヘッダを読むだけです。

[SegmentTree](../../../ds/range/SegmentTree.md) の `prod_eval(l, r, x)` と [PathProduct](../../../ds/tree/PathProduct.md) の `prod_eval(u, v, x)` は、この関係を使って区間や道の関数を合成せずに `x` へ当てます。計算量は $O(\log n)$ です。

```cpp
using Z= ZMod<998244353>;
using CM= monoid::Composite<Z>;
SegmentTree<CM> seg(f);
Z y= seg.prod_eval(l, r, x);  // CM::eval(seg.prod(l, r), x) と同じ
```
