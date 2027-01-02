---
title: 最大公約数のモノイド (monoid::Gcd)
documentation_of: ../../neo/base/core/algebra/monoid/Gcd.hpp
---

最大公約数のモノイド `monoid::Gcd<T>` の定義を置いています。値の型 `T` は整数型、単位元 `ti()` は 0、演算 `op` は `std::gcd` で、可換の印 (`commute`) と冪等の印 (`idempotent`) を名乗ります。

```cpp
template <class V> struct Gcd;  // ti は 0、op は std::gcd
```

値は 0 以上を使ってください。`std::gcd` は負の数の絶対値を返すので、負の値を入れると、区間が 1 要素のときだけ符号が残ります。

[SegmentTree](../../../ds/range/SegmentTree.md) に渡すと、区間の最大公約数を点の更新つきで求められます。

```cpp
#include "neo/base/core/algebra/monoid/Gcd.hpp"
#include "neo/base/ds/range/SegmentTree.hpp"

std::vector<long long> a= {12, 18, 24};
SegmentTree<monoid::Gcd<long long>> seg(a);
long long g= seg.prod(0, 3);  // 6。空の区間は 0
seg.set(1, 36);               // {12, 36, 24}
g= seg.prod(0, 3);            // 12
```

区間に値を足す操作も要るときは [RangeAddRangeGcd](../../../ds/range/RangeAddRangeGcd.md) を使います。
