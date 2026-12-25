---
title: 二重数 (DualNumber)
documentation_of: ../../neo/base/core/algebra/DualNumber.hpp
---

$a + b\varepsilon$ ($\varepsilon^2 = 0$) の形の数の型です。$T$ は `+`、`-`、`*`、`/`、`==`、`!=` で演算でき、`T()` と `T(1)` を作れる型です (`ZMod`、整数、浮動小数など)。

```cpp
template <class T> struct DualNumber {
  T a, b;  // a + b ε
  constexpr DualNumber();                              // 0 + 0 ε
  constexpr DualNumber(const T &x, const T &y = T());  // x + y ε。T からも作れる
  constexpr DualNumber operator-() const;
  friend constexpr DualNumber operator+(const DualNumber &l, const DualNumber &r);  // -、*、/ も
  constexpr DualNumber &operator+=(const DualNumber &r);  // -=、*=、/= も
  friend constexpr bool operator==(const DualNumber &l, const DualNumber &r);  // != も
  constexpr explicit operator bool() const;
};
```

演算は次の式で行います。

- $(a + b\varepsilon) + (c + d\varepsilon) = (a + c) + (b + d)\varepsilon$ です。差も同じです。
- $(a + b\varepsilon)(c + d\varepsilon) = ac + (ad + bc)\varepsilon$ です。
- $(a + b\varepsilon) / (c + d\varepsilon) = a / c + (bc - ad) / c^2 \varepsilon$ です ($c \neq 0$)。割り算は $T$ の `/` を使うので、`T` が整数のときは切り捨ての割り算になります。体の型では $c$ の逆元を掛けます。

```cpp
using Mint = ZMod<998244353>;
DualNumber<Mint> x(Mint(2), Mint(3)), y(Mint(4), Mint(5));
x + y;   // 6 + 8 ε
x * y;   // 8 + 22 ε
x / y;   // 1/2 + 1/8 ε
```

## 用途

$a$ を値、$b$ を微分係数 (傾き) とみなすと、積の規則で微分を一緒に計算できます。多項式や関数の値を `DualNumber` で求めると、1 回の評価で値と微分が得られます。

桁 DP では、$n$ 桁の数字列の値を $1 + (\text{その数})\varepsilon$ の形で持ちます。位置 $i$ (先頭を 0 とする) の数字 $d$ は $(1 + d \cdot 10^{n-1-i}\varepsilon)$ を掛けて足します。$\varepsilon^2 = 0$ なので、掛け合わせたときの $\varepsilon$ の係数は各桁の寄与の和になり、数字列の値そのものになります。受理される数字列の値を足し込むと、定数項が個数、$\varepsilon$ の係数が求める和になります。AtCoder ABC235 F (Variety of Digits) の提出がこの形で使います。

実装は自分で書きました。参考にした公開の実装は hitonanode の dual_number で、コードは写していません。

`ZMod<998244353>` と `double` で、和、差、積、商、複合代入、比較が定義の式と一致することを 20000 組の乱択で確かめました。
