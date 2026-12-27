---
title: 2 進有理数 (DyadicRational)
documentation_of: ../../../neo/base/core/algebra/DyadicRational.hpp
---

分母が 2 の冪の有理数の型です。整数部と、$2^{-63}$ 単位の小数部で持つので、表し方が 1 つに決まります。足し算と引き算 (と符号の反転) と、大小の比較ができます。

```cpp
class DyadicRational {
 DyadicRational();          // 0
 DyadicRational(double x);  // x を 2^-63 単位で下に丸めた値
 template <class LValue = double, class RValue = double>
 DyadicRational(const std::vector<LValue>& left, const std::vector<RValue>& right);  // 手の値から
 // initializer_list との組み合わせも 3 通りある
 double to_double() const;
 static DyadicRational read(std::string_view s);  // 十進の小数として読む (Scanner が呼ぶ)
 void write(std::string& out) const;              // to_double を最短の十進で書き足す (Printer が呼ぶ)
 bool operator==(const DyadicRational& r) const;  // !=、<、>、<=、>= も
 DyadicRational& operator+=(const DyadicRational& r);  // -= も
 DyadicRational operator-() const;                     // +、- も
 friend std::istream& operator>>(std::istream& is, DyadicRational& r);  // 十進の小数として読む
 friend std::ostream& operator<<(std::ostream& os, const DyadicRational& r);  // write と同じ形で出す
};
```

`read` と `write` と `operator>>` と `operator<<` は `to_double()` を経由します。`write` は、読み直して同じ `double` に戻る最短の桁数の十進 (`0.25`、`0.1`、`1e+15` など) で書きます。`read` は十進の小数を `double` として読んでから作るので、$2^{-53}$ より細かい位は落ちます。読めないトークンは 0 になります。`operator>>` は、ストリームからトークンを読めなかったときは値を変えません。

値は `integ_ + frac_ / 2^63` で、`frac_` は $0 \le \text{frac\_} < 2^{63}$ に取るので、同じ値の表し方は 1 つだけです。`double` から作ると、その値を $2^{-63}$ 単位で下に丸めた値になります。2 進有理数である `double` は、そのままの値になります。整数部は `int` に持つので、`double` から作るときは $|x| < 2^{31}$ を前提にします。

手の値の並びから作る形は、Conway の simplicity rule で、左の手の値の最大と右の手の値の最小の間にある、いちばん簡単な 2 進有理数を作ります。いちばん簡単なのは、整数が入るなら 0 にいちばん近い整数で、入らないなら分母がいちばん小さいものです。片方の並びが空なら、その側に境目が無いものとして同じ規則で選びます。どちらも空なら 0 です。右の最小が左の最大以下だと、数にならないので `assert` で止まります。

```cpp
DyadicRational half(std::vector<double>{0}, std::vector<double>{1});   // {0 | 1} = 1/2
DyadicRational three_quarter(std::vector<double>{0.5}, std::vector<double>{1});  // {1/2 | 1} = 3/4
DyadicRational zero(std::vector<double>{}, std::vector<double>{2.5});  // {| 2.5} = 0
DyadicRational minus_three(std::vector<double>{}, std::vector<double>{-2.5});  // {| -2.5} = -3
DyadicRational three(std::vector<double>{2.0}, std::vector<double>{}); // {2 |} = 3
```

掛け算と割り算はありません。倍にするときは `x + x` と書きます。`x += x` のように両側が同じ値を指しても正しく動きます。

左右の手の値の間が $2^{-63}$ より狭くて、その間に入る表せる値が無いときは、左の手の値を返します。

1 つの演算は $O(1)$ です。手の値の並びから作るのは、並びの長さの和に比例する時間です。`write` は最大 17 回 `snprintf` と `strtod` を呼びます。

今の Library の版から移したときに直した所が 3 つあります。

- `x += x` が違う値になる (0.5 で 2.0、正しくは 1.0)。`x -= x` は正しく動く。
- 左右の手の値の間が $2^{-63}$ より狭いときに `__builtin_clzll(0)` を呼び、未定義の動作になる。
- `operator>>` で数を読めなかったときに、初期化していない `double` を使う。
