---
title: 32 bit の法の還元の道具
documentation_of: ../../neo/base/core/nt/mod32.hpp
---

$1 \le M < 2^{32}$ の法を固定して回す還元の道具の u32 版です。値は 0 以上 $M$ 未満の u32 で持ち、`mod64.hpp` の道具と同じ口 (`mod`、`to`、`from`、`mul`、`plus`、`diff`、`norm`、`pow`) を持ちます。`Plantard32` は奇数の法を $M \le 2^{32}/\varphi$ ($\varphi$ は黄金比、2654435769) まで受け、`Div2By1Mod32` は $2^{32}$ 未満のすべての法 (偶数も合成数もよい) を受けます。$2^{30}$ 未満の法には値の型の `ZMod` があるので、こちらは $2^{30}$ 以上を主に使います。

```cpp
class Plantard32;  // 1 <= M <= 2^32/phi (2654435769) の奇数
constexpr Plantard32(unsigned m);
constexpr unsigned mod() const;
constexpr unsigned to(unsigned n) const;
constexpr unsigned from(unsigned a) const;
constexpr unsigned mul(unsigned l, unsigned r) const;
constexpr unsigned plus(unsigned l, unsigned r) const;
constexpr unsigned diff(unsigned l, unsigned r) const;
constexpr unsigned norm(unsigned n) const;
constexpr unsigned pow(unsigned a, unsigned long long e) const;

class Div2By1Mod32;  // 1 <= M < 2^32 (偶数も合成数もよい)
// Plantard32 と同じ口 (mod、to、from、mul、plus、diff、norm、pow)
```

## どちらを使うか

法が奇数で $2^{32}/\varphi$ 以下なら `Plantard32` です。積が u32 どうしの 32 bit で済み、還元が積の下位の加工と 1 回の 64 bit の積で終わります。$2^{31}$ 以上で $2^{32}/\varphi$ 以下の奇数の法も受けたかったので、加減算は u32 の和があふれたときも 1 回の引き算で直る形にしてあります。

法が偶数か、$2^{32}/\varphi$ を超えるなら `Div2By1Mod32` です。Plantard は $2^{64}$ での法の逆元を使うので、偶数は受けられません。$2^{32}/\varphi$ を超えると還元の結果が $M$ 以上になりうるので、これも受けません。`Div2By1Mod32` は $1$ から $2^{32} - 1$ までのすべての法を受けるので、法が素かどうかも偶奇も分からない所ではこちらを使います。

法が定数のときは `constexpr` のコンストラクタに定数を渡すと、前計算と `s = 0` の分岐がコンパイル時に畳まれます。`const Plantard32 md(998244353);` のような書き方です。

## `Plantard32`

法 $M$ を奇数の $M \le 2^{32}/\varphi$ に限った Plantard の還元です。値は $M$ 未満で持ち、$-x \cdot 2^{64} \bmod M$ の表現で表します。還元は 0 以上 $2^{64}$ 未満の $w$ から $-(w \cdot 2^{-64}) \bmod M$ を返すので、`mul(l, r)` は表現どうしの積を表現のまま返し、`from` は `reduce` そのものです。`ZMod` の `fixed()` が持つ Plantard の前計算と同じ式です。

`reduce` は、積の下位 32 bit を 1 で埋めてから $M$ を掛け、上位 64 bit を取ります。下位を 1 で埋めると結果が $M$ 未満に収まるので、最後の「$M$ 以上なら 0 にする」正規化が要りません。

`to(n)` は任意の u32 の $n$ を受けるので、$n \bmod M$ を 1 回求めてから表現に移します。$M$ が定数なら割り算はコンパイル時に畳まれます。`from` は $M$ 未満の表現を値に戻します。

`plus` は $M$ が $2^{31}$ を超えると u32 の和があふれうるので、u64 で和を取ってから $M$ を 1 回引きます。$M < 2^{32}/\varphi$ なので、$l + r < 2M < 2^{33}$ で、引くのは高々 1 回です。`diff` は `plus(l, M - r)` です。

## `Div2By1Mod32`

$1 \le M < 2^{32}$ のすべての法の div2by1 (Granlund–Montgomery) です。法を上位の bit が立つまで左にずらした $D = M \cdot 2^s$ と、$v = \lfloor (2^{64} - 1) / D \rfloor$ の下 32 bit を前計算し、積を 2 回の掛け算と 2 回の補正で還元します。法が $2^{31}$ 以上なら $s = 0$ なので、積をそのまま還元できます。$2^{31}$ 未満のときだけ積を $s$ だけずらしてから還元し、戻します。`mul` は $s = 0$ かどうかで 1 回分岐しますが、法が定数のときはコンパイラが分岐ごと畳みます。

値は 0 以上 $M$ 未満に正規化して持つので、`from` は恒等です。`to(n)` は $n \bmod M$ なので、$M$ が実行時の値だと 1 回の割り算が入ります。値が $M$ 未満と分かっている所では `from` との間でそのまま持ち回ってください。

## `ZMod` と `mod64.hpp` の道具との違い

- `ZMod` は法が $2^{30}$ 未満の値の型で、演算子で書けます。こちらの道具は値の型ではなく、u32 の値を受ける関数の集まりです。法が $2^{30}$ 以上なら `ZMod` の約束の外なので、こちらを使います。
- `mod64.hpp` の `Montgomery64` と `Div2By1Mod64` は値と積を u64 で持ちます。法が $2^{32}$ 未満なら、こちらの道具のほうが積が 32 bit で済み、値も半分の大きさで持てます。法が $2^{32}$ 以上なら `mod64.hpp` の道具を使います。
- `ZMod` は $2M$ 未満の冗長な表現を持ちますが、`Plantard32` と `Div2By1Mod32` は値を $M$ 未満に正規化して持ちます (`Montgomery64` の $2M$ 未満の表現のような余裕はありません)。

## 今の Library からの移し方

今の Library では、$2^{32}$ 未満の法を `MP_Mo32` (奇数の法 < 2^32 の Montgomery) と `MP_Na` (Barrett) が受けています。`set` を `to` に、`get` を `from` に読み替え、`mul`、`plus`、`diff`、`norm` は名前が同じです。

- `MP_Mo32` (奇数) は `Plantard32` に移せます。`MP_Mo32` は値を $2M$ 未満で持ち、`plus` と `diff` は $2M$ を法にして直しますが、`Plantard32` は値を $M$ 未満で持つので、`plus` と `diff` の直しが 1 回で済みます。値の範囲が変わるので、演算の途中で値の大きさに頼っている所は確かめてください。
- `MP_Na` (偶奇を問わない) は `Div2By1Mod32` に移せます。値はどちらもそのままの数で持ちます。
- `pow(x, k, md)` は `md.pow(x, k)` にします。値は表現のままなので、生の値から始めるときは `to` で移ってから呼びます。

`procon-judge` のハーネスが呼ぶ口 (`set`、`get`、`mul`、`plus`、`pow`) に合わせるには、提出の中で薄い `struct MP` を書いて `set` を `to` に、`get` を `from` に繋ぎます。`self/modulo-test` の `runtime-31` と `static-2pow32-1` の `lib-neo-plantard32.hpp` と `lib-neo-div2by1mod32.hpp` がその例です。
