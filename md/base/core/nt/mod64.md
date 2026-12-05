---
title: 64 bit の法の掛け算と実行時の法の型
documentation_of: ../../neo/base/core/nt/mod64.hpp
---

$1 \le M < 2^{63}$ の任意の法 (偶数も合成数もよい) の掛け算 `mul_mod` と累乗 `pow_mod`、と実行時に法を決める薄い型 `RuntimeMod64` です。法の上限 $2^{63}$ は、値どうしの和 $2M - 2$ が u64 に収まり、値が i64 にも収まることから来ます。

```cpp
constexpr unsigned long long mul_mod(unsigned long long a, unsigned long long b, unsigned long long m);
constexpr unsigned long long pow_mod(unsigned long long a, unsigned long long e, unsigned long long m);

class RuntimeMod64;
static void set_mod(unsigned long long m);  // 1 <= m < 2^63
static constexpr unsigned long long mod();
template <class T> constexpr RuntimeMod64(T n);
static constexpr RuntimeMod64 raw(unsigned long long x);
constexpr unsigned long long val() const;
constexpr RuntimeMod64 pow(unsigned long long e) const;
constexpr RuntimeMod64 inv() const;
static RuntimeMod64 read(std::string_view token);
void write(std::string& out) const;
```

## 掛け算と累乗の関数

`mul_mod(a, b, m)` は $ab \bmod m$ を返します。$a$ と $b$ は $m$ 以上でもかまいません。128 bit の積を 1 回の割り算で還元します (x86-64 では `divq`)。

`pow_mod(a, e, m)` は $a^e \bmod m$ を二分累乗で返します。$0^0 = 1$ で、$m = 1$ ならいつも 0 です。

どちらも速さはほぼ効かない場面向けです。法を固定した速い部品が要るときは `ZMod`、Montgomery、Barrett の側を使います。中国剰余定理で合成するときのように法が手続きの途中で変わる所や、行列の累乗、乱択のように回数が少ない所で使います。ハッシュのように回数が多くて法が $2^{61} - 1$ の所は、`GF2p61m1` を使います。

## `RuntimeMod64`

`RuntimeMod64` は `ZMod<0>` の 64 bit 版です。使う側の形 (四則演算と複合代入、単項の `-`、`==`、`!=`、`pow`、`inv`、`val`、`mod`、`read`、`write`、ストリームの入出力) を `ZMod` にそろえてあるので、`ZMod` を受ける書き方の所を置き換えられます。値は 0 以上 `mod()` 未満に正規化して持ちます。

`set_mod(m)` は $1 \le m < 2^{63}$ で法を決めます。既定の法は 1 で、法を変えると、それまでに作った値と `raw()` で作った値は使えなくなります。

整数からの変換は、128 bit 以下の整数型を受け、法で割った余りに直します。負の値も受けます。`raw(x)` は `mod()` 未満の $x$ を、還元しないでそのまま値にします。畳み込みの核が、法で割った余りを組む所で使います。

`inv()` は `neo/base/core/nt/inv_gcd.hpp` の拡張 Euclid の互除法で逆元を求めます。法と互いに素のときだけ逆元があり、そうでなければ assert で止まります。法が素数とは限らないので、フェルマーの小定理は使えません。

`pow(e)` は二分累乗で、掛け算のたびに `mul_mod` を呼びます。64 bit の $e$ で掛け算は 128 回までです。

文字の形は 10 進です。`read(token)` は符号と 10 進の桁を 18 桁ずつ法で畳みながら読み、10 万桁の数もそのまま読めます。`write(out)` は `val()` を 10 進で `out` の後ろに書き足します。ストリームの `<<` と `>>` は、中の整数のストリームの入出力をそのまま使います。`Scanner` と `Printer` は `read` と `write` を呼びます。

## `ZMod` との違い

- 法は $2^{63}$ 未満で、偶数でも合成数でもかまいません。`ZMod` は $2^{30}$ 未満です。
- 速さより、どの法でも動くことを優先しています。掛け算は 128 bit の割り算で、`ZMod` の Barrett よりずっと遅いです。
- `fixed()` のような前計算はありません。
- `inv()` は法と互いに素のときだけです。

今の Library の `ModInt<1234567891>` のように $2^{30}$ 以上 $2^{63}$ 未満の法の型で書いた提出は、`RuntimeMod64::set_mod(M)` を 1 回呼び、型の名前を `RuntimeMod64` に替えるだけで移せます。`ModInt_Runtime<MP_Na>` の置き換えにもなります。
