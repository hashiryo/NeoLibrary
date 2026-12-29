---
title: 分数 (Rational)
documentation_of: ../../neo/base/core/algebra/Rational.hpp
---

整数の比 `num / den` を持つ分数の型です。

```cpp
template <class Int, bool reduction = true> struct Rational {
 Int num, den;
 constexpr Rational();                        // 0/1
 constexpr Rational(Int n, Int d = 1);        // 符号を den > 0 にそろえ、reduction なら約分する
 constexpr Rational(const std::string& str);  // "n" か "n/d"。read と同じ
 static constexpr Rational read(std::string_view s);  // "n" か "n/d" を Int の範囲で読む (Scanner が呼ぶ)
 void write(std::string& out) const;                  // to_string と同じ形で書き足す (Printer が呼ぶ)
 static constexpr void reduce(Int& a, Int& b);
 static constexpr Rational raw(Int n, Int d); // 約分も符号のそろえもしない
 constexpr Rational operator-() const;
 constexpr Rational operator+(const Rational& r) const;  // -、*、/ も
 Rational& operator+=(const Rational& r);                 // -=、*=、/= も
 constexpr bool operator==(const Rational& r) const;      // !=、<、>、<=、>= も
 constexpr explicit operator bool() const;
 constexpr long double to_fp() const;
 constexpr explicit operator long double() const;         // double、float も
 constexpr Int floor() const;
 constexpr Int ceil() const;
 constexpr Rational abs() const;
 constexpr friend Int floor(const Rational& r);           // ceil、abs も
 std::string to_string() const;
 friend std::istream& operator>>(std::istream& is, Rational& r);
 friend std::ostream& operator<<(std::ostream& os, const Rational& r);
};
```

`read` と文字列のコンストラクタは同じもので、`"n"` か `"n/d"` を `Int` の範囲で読みます (`__int128` の `Int` も読めます)。`d` が負なら、2 引数のコンストラクタと同じく符号をそろえます。`raw` で作ると符号も約分もそろえませんが、`den` が負のままの値でも、比較、`==`、`floor`、`ceil`、`abs` は値どおりに動きます。`write` は `to_string` と同じ形 (`num` と、`den` が 1 でなければ `"/den"`。`num` が 0 なら `"0"`) で `out` の後ろに書き足します。

`reduction = true` のときは、作るときと `+`、`-`、`*`、`/` のたびに約分します。`*` と `/` は、掛ける前に斜めに約分してから掛けるので、途中の値が小さく収まります。`+` と `-` は通分してから約分するので、`num * r.den`、`r.num * den`、`den * r.den` が `Int` に収まる範囲で使います (`long long` では、分母が $3 \times 10^9$ 同士だと足りません)。`reduction = false` のときは約分しないので、式の途中の値の大きさを自分で見積もって使います。

`Int` は 64 bit までの整数型と `__int128` です。64 bit までの型の約分は [gcd](../nt/gcd.md) で、`__int128` はその gcd が受けないので、このヘッダの中で Euclid で求めます。

`den = 0` は ±∞ として扱い、大小の比較と `==`、`!=` がそのまま使えます。`std::numeric_limits` は `max()` を 1/0、`min()` を 1/`INT_MAX` (0 のすぐ上の正の値)、`lowest()` を -1/0 にしています。

`floor`、`ceil`、`abs` はメンバと同名の friend 関数の両方があります。`using namespace std` の下でも、`Rational` を引数にしたときは friend のほうが選ばれます。

```cpp
// 単峰な f(t) = ((t + a) (t + 1) + b) / (t + 1) を、Fibonacci 探索に渡す
auto f= [&](long long t) { return Rational<__int128, false>((__int128)(t + a) * (t + 1) + b, t + 1); };
```

1 つの四則は $O(1)$ 回の掛け算と約分です。約分の gcd は $O(\log \max(|num|, |den|))$ です。
