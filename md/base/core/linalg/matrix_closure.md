---
title: Matrix の閉包
documentation_of: ../../neo/base/core/linalg/matrix_closure.hpp
---

[Matrix](Matrix.md) の正方行列の閉包 $A^* = I \oplus A \oplus A^2 \oplus \cdots$ を、行列を写して返す包みです。中では [closure](closure.md) の口を呼びます。

```cpp
template <class X> Matrix<X> closure(const Matrix<X>& a);
template <class X> Matrix<X> closure_with_cycle(const Matrix<X>& a);
```

`closure(a)` は条件 2 (どの閉路でも $1 \oplus c = 1$) の半環で使い、引数は変えずに閉じた行列を返します。`closure_with_cycle(a)` は条件 3 の閉包で、`M::star` を持つ半環 (MinPlus、MaxPlus) だけで使え、閉路を回ると 1 より良くなる対に印を付けます。どちらも正方行列でなければ `assert` で止まります。要素の型が `bool` の `Matrix<OrAnd>` は、`a` が `std::vector<bool>` になるため使えません。閉包が成り立つ条件と中身は [closure](closure.md) にあります。

```cpp
#include "neo/base/core/algebra/semiring.hpp"
#include "neo/base/core/linalg/matrix_closure.hpp"
Matrix<MinPlus<int>> a = {{0, 5}, {MinPlus<int>::INF, 0}};
Matrix<MinPlus<int>> c = closure(a);  // 全点対の最短路
```

[Matrix.hpp](Matrix.md) はこのヘッダを読みません。閉包を使わない提出が closure.hpp を読まずに済むよう、Matrix を受ける包みだけをこちらに置いています。
