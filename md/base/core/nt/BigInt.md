---
title: 多倍長整数
documentation_of: ../../neo/base/core/nt/BigInt.hpp
---

符号つきの多倍長整数です。桁は `u32` で $10^9$ 進法に持ち、積は 3 素数の NTT、割り算は Knuth の D と Newton 法で行います。

入出力が 10 進ならこの型を、16 進や bit 演算が主なら $2^{32}$ 進法の [BinaryBigInt](./BinaryBigInt.md) を使います。BinaryBigInt は 16 進の入出力が桁数に比例し、この型は 16 進の入出力に基数の変換が要ります。

```cpp
struct BigInt {
  BigInt();
  template <class T> BigInt(T v);          // 整数型から
  explicit BigInt(const std::string& s);   // 10 進の文字列から
  static BigInt read(std::string_view s);  // 10 進のトークンから (Scanner が呼ぶ)
  std::string to_string() const;
  void write(std::string& out) const;      // 10 進で out の後ろに書き足す (Printer が呼ぶ)
  static BigInt from_hex(std::string_view s);  // 16 進の文字列から
  std::string to_hex() const;              // 16 進の文字列へ
  // 比較 (== != < <= > >=)、+ - * / %、単項 -、+= -= *= /= %=
  // ostream と istream の演算子は 10 進
};
friend void divmod(const BigInt& a, const BigInt& b, BigInt& q, BigInt& r);
friend BigInt gcd(const BigInt& a, const BigInt& b);  // |a| と |b| の最大公約数 (符号なし)
```

この型の文字の形は 10 進です。`read` と `write` と `ostream` と `istream` の演算子は 10 進で、`Scanner` と `Printer` からそのまま使えます。16 進は別の基数なので、重いことが名前で分かる `from_hex` と `to_hex` で呼びます。`read` は文字列の構築子と同じく符号 ('+' と '-' を複数でも) を受け、先頭の 0 は無視します。`write` は `to_string` と同じ形で、`out` の後ろに書き足します。

除算は C++ と同じ切り捨てで、余りの符号は割られる数に合わせます。0 の符号は正で、`to_string` は "0" を返します。$10^9$ 進法にしたのは、10 進の入出力が桁数に比例する割り算だけで済むためです ($2^{32}$ 進法だと基数の変換にもう 1 回多倍長の割り算が要ります)。桁の値は $10^9$ 未満で、NTT の素数 (最小 880803841) の 2 倍未満なので、法を取るのは条件つきの引き算 1 回で足ります。

16 進の入出力は `from_hex` と `to_hex` です。`from_hex` は符号 ('+' と '-' を複数でも) と "0x"/"0X" の接頭辞を受け、桁は大文字と小文字のどちらでもよく、先頭の 0 は無視します。`to_hex` は負の数に '-' を付け、桁は大文字で、先頭に 0 を付けず、0 は "0" を返します (yosupo の 16 進の多倍長の 3 問の入出力の形に合わせています)。内部が $10^9$ 進法なので基数の変換が必要で、16 進の桁を $16^{15}$ ($= 2^{60}$ で u64 に収まる) の塊に分け、塊の数が 2 の冪になるよう上を 0 で埋めます。`from_hex` は区間を半分 ($h$ 個の塊) に分けて $16^{15h}$ を掛けて足す分割統治、`to_hex` は $16^{15h}$ で割って上と下に分ける分割統治で、どちらも $O(M(n) \log n)$ です。$(16^{15})^{2^j}$ の表は変換の中で作り、使い回します。`to_hex` の塊の数は、10 進の桁数 $D$ から 16 進の桁数の上界 $\lceil D \log_{16} 10 \rceil$ を出して決めます。

積は、小さい側が 64 桁以下なら素朴な二重ループ、それより大きければ 3 素数の NTT (`CrtEngine<Ntt>` の `conv_at`) と Garner です。係数の上界 $\min(n, m)(10^9 - 1)^2$ は 3 素数の積 (約 $2^{89.2}$) 未満でなければなりませんが、実際の大きさでは問題になりません。

## 核の選び方と大きさ

このヘッダは [crt.hpp](../convolve/crt.md) と ntt.hpp を読み、積は既定の核 (AVX2) の `Crt` で回します。BigInt.hpp より先に [ntt_scalar.hpp](../convolve/ntt_scalar.md) を読むと crt.hpp が ntt.hpp を読まなくなり、積は `CrtEngine<NttScalar>` で回ります。

提出用の展開 ([ntt.md](../convolve/ntt.md) の「Codeforces の 64 KiB に収める」の節) のバイト数は、既定の核で 103,800、ntt_scalar.hpp を先に読む形で 112,154 です。後者は使っていない枝の ntt.hpp も展開されるためで、それを除いた見積もりは 66,543 です。本体 (26.7 KiB) と共通部 (is_prime、naive、mmap_alloc で 19.6 KiB) が大きいので、スカラーの核にしても 64 KiB (65,536) には入りません。64 KiB に収めるには共通部を減らすか本体を分けるかの仕事が要ります。

割り算は、除数か商が 24 桁以下のときと除数が 512 桁以下のときは Knuth の D、大きいときは Newton 法です。Newton 法は正規化した除数の逆数 $I \approx \lfloor \mathrm{BASE}^{m+K} / b \rfloor$ を 2 段で詰めます。作業の桁 ($m \times (p + 1)$ の積) で $p$ が半分まで倍々に詰めてから、答えの桁 (全体の積) で 2 回だけ詰めます。切り捨てを答えの桁で行うのが肝で、作業中の桁で切ると、切り捨ての 1 が答えの $\mathrm{BASE}^{K-p}$ 倍になり、誤差の漸化式 $e \leftarrow (b/\mathrm{BASE}^m) e^2 + 1$ に不動点が無くなって収束しません。

$10^9$ 進法の桁をそのまま持つので、yosupo の division-of-big-integers (200 万桁まで) はこの 1 本で通ります。今の Library の BigInt ($10^{15}$ 進、4 素数の NTT) と比べて 1.5 倍ほど遅いです。

`gcd` は Lehmer の gcd です。上 3 桁 (10 進 27 桁) の近似で Euclid の商を続けて求め、2×2 の整数行列にまとめてから全体に掛けます。行列の成分は $2^{59}$ 未満のまま使い、それを超えそうになったら、そこまでを 1 回の掛け算と足し算で全体に掛けます。全体に掛ける掛け算は、$10^9$ 進の下 2 桁に分けて u32 を掛ける道を 2 回通します (128 bit の割り算をしない)。Fibonacci の隣り合う 2 数 ($10^4$ 桁) で、割り算の Euclid が手元の Apple M2 で 455 ms、この形が 13.3 ms です。2 進の gcd は 365 ms でした。
