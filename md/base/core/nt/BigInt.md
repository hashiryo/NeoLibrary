---
title: 多倍長整数
documentation_of: ../../neo/base/core/nt/BigInt.hpp
---

符号つきの多倍長整数です。$10^9$ 進で持つので、10 進の文字列との変換が桁数に比例します。16 進の入出力や、シフトとビットごとの演算が主なら、$2^{32}$ 進の [BinaryBigInt](BinaryBigInt.md) を使います。

```cpp
struct BigInt {
  BigInt();                                    // 0
  template <class T> BigInt(T v);              // 整数型から
  explicit BigInt(const std::string& s);       // 10 進の文字列から
  static BigInt from_decimal(std::string_view s);
  static BigInt from_hex(std::string_view s);
  std::string to_decimal() const;
  std::string to_string() const;               // to_decimal と同じ
  std::string to_hex() const;
  static BigInt read(std::string_view s);      // 10 進。Scanner が呼ぶ
  void write(std::string& out) const;          // 10 進で out の後ろに書き足す。Printer が呼ぶ
  bool is_zero() const;
  BigInt abs() const;
  // 比較 (== != < <= > >=)、+ - * / %、単項 -、+= -= *= /= %=
  // ostream と istream の演算子は 10 進
};
int cmp(const BigInt& a, const BigInt& b);     // a < b なら負、a = b なら 0、a > b なら正
void divmod(const BigInt& a, const BigInt& b, BigInt& q, BigInt& r);
BigInt gcd(const BigInt& a, const BigInt& b);  // |a| と |b| の最大公約数
```

- 除算は C++ と同じ切り捨てで、余りの符号は割られる数に合わせます。
- 文字列を読む関数は、符号 (`+` と `-` を複数でも) を受け、先頭の 0 を無視します。`from_hex` は `0x` と `0X` の接頭辞も受け、大文字と小文字を区別しません。
- 文字列へ直す関数は先頭に 0 を付けず、0 は `0` にします。16 進の文字は大文字です。
- 0 の符号は正です。

$n$ 桁の数の計算量は次のとおりです。算法は [basic_bigint.hpp](basic_bigint.md) に書いてあります。

| 演算 | 計算量 |
| --- | --- |
| 足し算、引き算、比較、10 進の読み書き | $O(n)$ |
| 積、割り算 | $O(n \log n)$ |
| 16 進の読み書き | $O(n \log^2 n)$ |
| 最大公約数 | $O(n^2)$ |
