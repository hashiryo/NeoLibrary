---
title: 2 進の多倍長整数
documentation_of: ../../neo/base/core/nt/BinaryBigInt.hpp
---

符号つきの多倍長整数です。桁は `u32` で $2^{32}$ 進法に持ち、16 進の入出力が桁数に比例します。10 進の入出力は基数の変換を分割統治で行い、積は 3 素数の NTT、割り算は Knuth の D と Newton 法で、[BigInt](./BigInt.md) と同じ作りです。

```cpp
struct BinaryBigInt {
  BinaryBigInt();
  template <class T> BinaryBigInt(T v);                    // 整数型から
  static BinaryBigInt from_decimal(std::string_view s);    // 10 進の文字列から
  std::string to_decimal() const;
  static BinaryBigInt from_hex(std::string_view s);        // 16 進の文字列から
  std::string to_hex() const;
  static BinaryBigInt read(std::string_view s);            // 16 進のトークンから (Scanner が呼ぶ)
  void write(std::string& out) const;                      // 16 進で out の後ろに書き足す (Printer が呼ぶ)
  BinaryBigInt abs() const;
  // 比較 (== != < <= > >=)、+ - * / %、単項 -、+= -= *= /= %=
  // << >> と <<= >>=、& | ^ (0 以上の値どうし)
  // ostream と istream の演算子は 16 進
};
friend void divmod(const BinaryBigInt& a, const BinaryBigInt& b, BinaryBigInt& q, BinaryBigInt& r);
```

この型の文字の形は 16 進です。`read` と `write` と `ostream` と `istream` の演算子は 16 進で、`Scanner` と `Printer` からそのまま使えます。10 進は別の基数なので、重いことが名前で分かる `from_decimal` と `to_decimal` で呼びます。

除算は C++ と同じ切り捨てで、余りの符号は割られる数に合わせます。0 の符号は正で、`to_decimal` と `to_hex` は "0" を返します。$2^{32}$ 進法にしたのは、16 進の 8 文字がそのまま 1 桁に収まり、基数の変換が要らないためです。`BigInt` の $10^9$ 進法は 10 進の入出力が桁数に比例する代わりに、16 進の入出力に基数の変換が要ります。入出力が 10 進なら `BigInt`、16 進や bit 演算ならこの型を使います。`BigInt` との直接の変換の口は無く、10 進の文字列を通せば変換できます。

16 進の入出力は `from_hex` と `to_hex` です。`from_hex` は符号 ('+' と '-' を複数でも) と "0x"/"0X" の接頭辞を受け、桁は大文字と小文字のどちらでもよく、先頭の 0 は無視します。`to_hex` は負の数に '-' を付け、桁は大文字で、先頭に 0 を付けず、0 は "0" を返します。どちらも 8 文字と 1 桁の対応で読む・書くだけなので、$O(n)$ です。

10 進の入出力は `from_decimal` と `to_decimal` です。10 進の 9 文字を $10^9$ の塊にして、塊の数が 2 の冪になるよう上を 0 で埋めます。`from_decimal` は区間を半分 ($h$ 個の塊) に分けて $(10^9)^h$ を掛けて足す分割統治、`to_decimal` は同じ冪で割って上と下に分ける分割統治で、どちらも $O(M(n) \log n)$ です。$(10^9)^{2^j}$ の表は変換の中で作ります。`from_decimal` は符号 ('+' と '-' を複数でも) を受け、先頭の 0 は無視します。`to_decimal` は負の数に '-' を付け、先頭に 0 を付けず、0 は "0" を返します。

積は、小さい側が 64 桁以下なら素朴な二重ループ、それより大きければ 3 素数の NTT (`crt_engine<Ntt>` の `conv_at`) と Garner です。桁が $2^{32}$ 未満なので NTT の素数で割った余りを渡します。係数の上界 $\min(n, m)(2^{32} - 1)^2$ は 3 素数の積 (約 $2^{89.2}$) 未満でなければなりませんが、$\min(n, m)$ が $2^{25}$ 桁 (16 進で $2^{28}$ 文字) まで覆うので、実際の大きさでは問題になりません。

割り算は、除数か商が 24 桁以下のときと除数が 512 桁以下のときは Knuth の D、大きいときは Newton 法です。Newton 法は正規化した除数の逆数 $I \approx \lfloor \mathrm{BASE}^{m+K} / b \rfloor$ を、作業の桁で倍々に詰めてから答えの桁で 2 回詰めます。切り捨てを答えの桁で行うのが肝で、`BigInt` と同じ形です。

シフトは、32 の倍数の桁の移動と、32 bit 未満のずらしで行います。`>>` は負の数で床 (算術シフト) になります。`-1 >> 1` は -1 で、切り捨ての `/` とは違います。`&`、`|`、`^` は 0 以上の値どうしだけを受け、負の数を渡すと assert で止まります。ビットごとの演算にするため、負の数の無限の符号拡張は扱いません。
