---
title: 64 bit の法の掛け算と、還元の道具、実行時の法の型
documentation_of: ../../neo/base/core/nt/mod64.hpp
---

$1 \le M < 2^{63}$ の任意の法 (偶数も合成数もよい) の掛け算 `mul_mod` と累乗 `pow_mod`、実行時に法を決める薄い型 `RuntimeMod64`、法を固定して速く回す還元の道具 `Montgomery64` と `Div2By1Mod64` です。`mul_mod` と `RuntimeMod64` はどの法でも動くことを優先し、速さの要る所は道具の側を使います。法の上限 $2^{63}$ は、値どうしの和 $2M - 2$ が u64 に収まり、値が i64 にも収まることから来ます。

```cpp
constexpr unsigned long long mul_mod(unsigned long long a, unsigned long long b, unsigned long long m);
constexpr unsigned long long pow_mod(unsigned long long a, unsigned long long e, unsigned long long m);

class Montgomery64;  // 1 <= M < 2^62 の奇数
constexpr Montgomery64(unsigned long long m);
constexpr unsigned long long mod() const;
constexpr unsigned long long to(unsigned long long n) const;
constexpr unsigned long long from(unsigned long long a) const;
constexpr unsigned long long mul(unsigned long long l, unsigned long long r) const;
constexpr unsigned long long plus(unsigned long long l, unsigned long long r) const;
constexpr unsigned long long diff(unsigned long long l, unsigned long long r) const;
constexpr unsigned long long norm(unsigned long long n) const;
constexpr unsigned long long pow(unsigned long long a, unsigned long long e) const;

class Div2By1Mod64;  // 1 <= M < 2^64 (偶数も合成数もよい)
// Montgomery64 と同じ口 (mod、to、from、mul、plus、diff、norm、pow)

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

`mul_mod(a, b, m)` は $ab \bmod m$ を返します。$a$ と $b$ は $m$ 以上でもかまいません。128 bit の積の剰余を取ります。x86-64 の GCC では libgcc の `__umodti3` の呼び出しになるので、遅いです。

`pow_mod(a, e, m)` は $a^e \bmod m$ を二分累乗で返します。$0^0 = 1$ で、$m = 1$ ならいつも 0 です。

どちらも速さはほぼ効かない場面向けです。法を固定した速い部品が要るときは `ZMod`、`Montgomery64`、`Div2By1Mod64` の側を使います。中国剰余定理で合成するときのように法が手続きの途中で変わる所や、行列の累乗、乱択のように回数が少ない所で使います。ハッシュのように回数が多くて法が $2^{61} - 1$ の所は、`GF2p61m1` を使います。

## 還元の道具

法を固定して何度も掛ける所では、前計算を持った還元の道具を使います。どちらの道具も値は u64 のまま持ち、`to` で道具の表現に移り、`from` で 0 以上 `mod()` 未満の値に戻します。`mul`、`plus`、`diff`、`norm`、`pow` は表現のまま受け取って表現のまま返すので、途中で値の型を作りません。64 bit 級の法は `ZMod` のような値の型にはしません (algo-notes の `modint_design` で合意した方向です)。

`Montgomery64` は $1 \le M < 2^{62}$ の奇数の法の Montgomery です。値は 0 以上 $2M$ 未満で持つので、足し算と引き算は $2M$ を法にして 1 回直すだけで済みます。$M < 2^{62}$ は、$2M < 2^{63}$ にして引き算の符号を 1 回のシフトで見るためです。`to(n)` は任意の u64 の $n$ を受け、$nR \bmod M$ ($R = 2^{64}$) を $2M$ 未満で返します。掛け算は積の下位 64 bit に $M^{-1} \bmod 2^{64}$ を掛けて $M$ 倍し、その上位を積の上位から引きます。

`Div2By1Mod64` は $1 \le M < 2^{64}$ の任意の法 (偶数も合成数もよい) の div2by1 (Granlund–Montgomery) です。値は 0 以上 $M$ 未満に正規化して持つので、`from` は恒等です。法を上位の bit が立つまで左にずらした $D = M \cdot 2^s$ と、$v = \lfloor (2^{128} - 1) / D \rfloor$ の下 64 bit を前計算し、積を 2 回の掛け算と 2 回の補正で還元します。法が $2^{63}$ 以上なら $s = 0$ なので、積をそのまま還元できます。$2^{63}$ 未満のときだけ積を $s$ だけずらしてから還元し、戻します。`mul` は $s = 0$ かどうかで 1 回分岐しますが、法が定数のときはコンパイラが分岐ごと畳みます。`Montgomery64` と違って法が $2^{63}$ 以上でも使えますが、奇数の法が $2^{62}$ 未満なら掛け算の短い `Montgomery64` のほうを選びます。`to(n)` は $n \bmod M$ なので、$M$ が実行時の値だと 1 回の割り算が入ります。値が $M$ 未満と分かっている所では `from` との間でそのまま持ち回ってください。

`plus` の繰り上がりの補正は、`if` ではなくマスクの算術で書いてあります。`if` にすると、法が定数のときに GCC は積のたびに分岐を残し、値が一様なら半分ほどの確率で外れる分岐になります。`self/modulo-test/static-2pow64-1` で `div2by164.hpp` に 1.49 倍負けていたのは、この分岐によると見ています (2026-12-05)。

法が定数のときは、`constexpr` のコンストラクタに定数を渡すと前計算がコンパイル時に畳まれます。`const Montgomery64 md(998244353);` のような書き方です。x86_64 の clang (`-O2 -march=x86-64-v3`) の `-S` では、`static-2pow40-1` の鎖の内側のループが、今の Library の `MP_Mo64` を使ったループと命令の列まで一致しました。

`pow(a, e)` は表現の $a$ の $e$ 乗を表現のまま返します。生の値 $a$ の累乗が要るときは `from(pow(to(a), e))` と書きます。`to(1)` から始める二分累乗で、$e$ は 64 bit までです。

## `RuntimeMod64`

`RuntimeMod64` は `ZMod<0>` の 64 bit 版です。使う側の形 (四則演算と複合代入、単項の `-`、`==`、`!=`、`pow`、`inv`、`val`、`mod`、`read`、`write`、ストリームの入出力) を `ZMod` にそろえてあるので、`ZMod` を受ける書き方の所を置き換えられます。値は 0 以上 `mod()` 未満に正規化して持ちます。

`set_mod(m)` は $1 \le m < 2^{63}$ で法を決めます。既定の法は 1 で、法を変えると、それまでに作った値と `raw()` で作った値は使えなくなります。

整数からの変換は、128 bit 以下の整数型を受け、法で割った余りに直します。負の値も受けます。`raw(x)` は `mod()` 未満の $x$ を、還元しないでそのまま値にします。畳み込みの核が、法で割った余りを組む所で使います。

`inv()` は `neo/base/core/nt/inv_gcd.hpp` の拡張 Euclid の互除法で逆元を求めます。法と互いに素のときだけ逆元があり、そうでなければ assert で止まります。法が素数とは限らないので、フェルマーの小定理は使えません。

法が $2^{32}$ 以下なら積が 64 bit に収まるので、掛け算は 64 bit の割り算で還元します。それより大きい法では `mul_mod` (128 bit の割り算) を呼びます。x64 の clang は、64 bit の割り算に分けると大きいループで遅くなったので、法によらず `mul_mod` を呼びます。`pow(e)` は二分累乗で、64 bit の $e$ で掛け算は 128 回までです。

文字の形は 10 進です。`read(token)` は符号と 10 進の桁を 18 桁ずつ法で畳みながら読み、10 万桁の数もそのまま読めます。`write(out)` は `val()` を 10 進で `out` の後ろに書き足します。ストリームの `<<` と `>>` は、中の整数のストリームの入出力をそのまま使います。`Scanner` は、18 桁までのトークンを整数で読んでから剰余にし、それより長いトークンを `read` で読みます。`Printer` は `val()` を整数として書きます。

## `ZMod` との違い

- `ZMod` は法が $2^{30}$ 未満の値の型で、演算子で書けます。`RuntimeMod64` は法が $2^{63}$ 未満の値の型で、形は `ZMod<0>` にそろえてあります。掛け算は `ZMod` より重いので、法が $2^{30}$ 未満なら `ZMod` を使います。
- `Montgomery64` と `Div2By1Mod64` は値の型ではありません。値は u64 のままで、`to`、`from`、`mul`、`plus` を通して扱います。法の範囲は `Montgomery64` が $2^{62}$ 未満の奇数、`Div2By1Mod64` が $2^{64}$ 未満のすべてです。
- `ZMod` は $2M$ 未満の冗長な表現と `fixed()` の前計算を持ちます。`Montgomery64` は冗長な表現だけを持ち、`Div2By1Mod64` は正規化した値だけを持ちます。どちらにも `fixed()` はありません。
- `RuntimeMod64` の `inv()` と違い、道具には逆元がありません。逆元は法と互いに素のときに `pow_mod(a, M - 2, M)` (素数の法) か `inv_gcd` で求めます。

## 今の Library からの移し方

今の Library の還元 (`mylib/internal/Remainder.hpp`) は、型の名前を替えて `set` と `get` を `to` と `from` に読み替えるだけで移せます。`plus`、`diff`、`norm`、`mul` は名前も引数も同じです。

- `MP_Mo64` (奇数の法 $< 2^{62}$ の Montgomery) は `Montgomery64` に移します。値の持ち方 ($2M$ 未満) も式も同じです。
- `MP_D2B1_1` (法 $< 2^{63}$) と `MP_D2B1_2` (法 $< 2^{64}$) は、どちらも `Div2By1Mod64` に移します。1 つの型で両方の範囲をまかないます。
- `MP_Mo32` (奇数) と `MP_Na` (偶奇を問わない) (法 $< 2^{32}$) は、`mod32.hpp` の `Plantard32` と `Div2By1Mod32` に移します。値が u32 のままなので、$2^{30}$ 以上の法では 64 bit の道具より鎖が短くなります。$2^{30}$ 未満の法は `ZMod` を使います。
- `pow(x, k, md)` は `md.pow(x, k)` にします。値は表現のままなので、生の値から始めるときは `to` で移ってから呼びます。

`procon-judge` のハーネスが呼ぶ口 (`set`、`get`、`mul`、`plus`、`pow`) に合わせるには、提出の中で薄い `struct MP` を書いて `set` を `to` に、`get` を `from` に繋ぎます。`self/modulo-test` の `runtime-62` と `static-2pow40-1` の `lib-neo.hpp` がその例です。

$2^{61} - 1$ の法は `GF2p61m1` を使います。$2^{61} \equiv 1$ なので、積を 61 bit で 1 回折るだけで還元でき、掛け算 1 回で還元が終わります。`Montgomery64` の還元は掛け算 2 回なので、依存の鎖がその分短くなります。$2^{64} - 1$ の法は `Div2By1Mod64` で扱います。法が定数なので、前計算がコンパイル時に畳まれます。
