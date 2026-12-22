---
title: 2 進の多倍長整数
documentation_of: ../../neo/base/core/nt/BinaryBigInt.hpp
---

符号つきの多倍長整数です。$2^{32}$ 進で持つので、16 進の文字列との変換が桁数に比例し、シフトとビットごとの演算ができます。10 進の入出力が主なら、$10^9$ 進の [BigInt](BigInt.md) を使います。

```cpp
struct BinaryBigInt {
  BinaryBigInt();                                  // 0
  template <class T> BinaryBigInt(T v);            // 整数型から
  static BinaryBigInt from_decimal(std::string_view s);
  static BinaryBigInt from_hex(std::string_view s);
  std::string to_decimal() const;
  std::string to_hex() const;
  static BinaryBigInt read(std::string_view s);    // 16 進。Scanner が呼ぶ
  void write(std::string& out) const;              // 16 進で out の後ろに書き足す。Printer が呼ぶ
  bool is_zero() const;
  BinaryBigInt abs() const;
  // 比較 (== != < <= > >=)、+ - * / %、単項 -、+= -= *= /= %=
  // << >> と <<= >>=、& | ^ (0 以上の数どうし)
  // ostream と istream の演算子は 16 進
};
int cmp(const BinaryBigInt& a, const BinaryBigInt& b);
void divmod(const BinaryBigInt& a, const BinaryBigInt& b, BinaryBigInt& q, BinaryBigInt& r);
BinaryBigInt gcd(const BinaryBigInt& a, const BinaryBigInt& b);
```

- `read`、`write` と stream の演算子は 16 進です。10 進で読み書きするときは `from_decimal` と `to_decimal` を使います。取り違えないよう、文字列のコンストラクタと `to_string` は置いていません。
- `a >> s` は $\lfloor a / 2^s \rfloor$ です。負の数も床に丸めるので `-1 >> 1` は $-1$ で、0 に向けて丸める `/` とは違います。
- `&`、`|`、`^` に負の数を渡すと assert で止まります。
- 除算の丸め方、文字列の形、符号の扱いは `BigInt` と同じです。`BigInt` との変換は、10 進の文字列を通します。

$n$ 桁の数の計算量は次のとおりです。算法は [basic_bigint.hpp](basic_bigint.md) に書いてあります。

| 演算 | 計算量 |
| --- | --- |
| 足し算、引き算、比較、シフト、ビットごとの演算、16 進の読み書き | $O(n)$ |
| 積、割り算 | $O(n \log n)$ |
| 10 進の読み書き | $O(n \log^2 n)$ |
| 最大公約数 | $O(n^2)$ |
