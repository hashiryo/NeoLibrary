---
title: 1 次関数の合成 (monoid::Composite)
documentation_of: ../../../neo/base/ds/range/segtree/Composite.hpp
---

1 次関数の合成のモノイド `monoid::Composite<Z>` です。値 `{a, b}` は $x \mapsto ax + b$ で、`op(f, g)` は `f` を先に、`g` をあとに当てた関数です。`eval(f, x)` で $f(x)$ を返します。

定義は core の [monoid/Composite](../../../core/algebra/monoid/Composite.md) にあります。このヘッダはそれを読むだけで、速い木は持ちません。`SegmentTree` は二分木の汎用の形で受けます。

```cpp
using Z= ZMod<998244353>;
using CM= monoid::Composite<Z>;
SegmentTree<CM> seg(f);
seg.set(i, {c, d});                  // f[i] = (x -> c x + d)
Z y= CM::eval(seg.prod(l, r), x);    // f[r - 1](...f[l](x)...)
```

[SegmentTree](../SegmentTree.md) に渡しても中身は二分木の汎用の形のままで、区間の積は覆う節へ飛んで左右の 2 本の鎖を交互に畳みます。procon-judge の yosupo-point-set-range-composite では、この形が Montgomery で書いた書き比べの提出より速いです。`eval` を持つので `SegmentTree<CM>` の `prod_eval(l, r, x)` も使えますが、この問題では `prod` してから `eval` するほうが速いです。区間代入と合わせるときは [AssignProd](AssignProd.md) に渡します。
