---
title: 単独の NTT の核
documentation_of: ../../neo/base/core/convolve/ntt.hpp
---

`ZMod<P>` (P は NTT に使える素数) の畳み込みを、基数 4 の NTT で求める核です。既定の核で、中身は 8 レーンの AVX2 の実装 `NttSimd` です。核は名前で選びます。

- 既定の `ntt.hpp` は [ntt_simd.hpp](ntt_simd.md) を読んで `using Ntt= NttSimd;` を置きます。分岐は書いていません。x86 は `<immintrin.h>`、ほかは SIMDe で同じ道を通ります。
- スカラーの核は [ntt_scalar.hpp](ntt_scalar.md) の `NttScalar` です。速さは落ちますが、ベクトルを使わないので、どの処理系でもそのまま組めます。1 ファイルに展開した大きさも小さくなります。
- 1 つの翻訳単位に include する核は 1 本だけです。2 本目を include するとエラーになります。核どうしを比べるときは提出を分けます。

どちらの核も口は同じです。`P` は `ntt_friendly<P>` を満たす素数です。

```cpp
struct NttSimd {  // NttScalar も同じ口
 template <class K> static void convolve_range(const K* a, int n, const K* b, int m, int lo, int hi, K* out);
 // 1 点ごとの値に替える変換と、その逆
 template <unsigned P> static void dft(ZMod<P>* a, int n);
 template <unsigned P> static void idft(ZMod<P>* a, int n);
 // 巡回の積を、変換と積と逆変換に分けて回す (下の「変換の使い回し」)
 template <unsigned P> static void forward(ZMod<P>* a, int l, int pad= 0);
 template <unsigned P> static void inverse(ZMod<P>* a, int l, int pad= 0);
 template <bool add= false, unsigned P> static void mul(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l);
 template <unsigned P> static void times(ZMod<P>* a, const ZMod<P>* b, int l, int zero= 0, int drop= 0);
 template <unsigned P> static void product(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l, int drop= 0);
 template <unsigned P> static void product_sum(ZMod<P>* dst, const ZMod<P>* const* a, const ZMod<P>* const* b, int terms, int l, int drop= 0);
 template <int par, unsigned P> static void graeffe(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l);
 template <unsigned P> static void graeffe_up(ZMod<P>* dst, const ZMod<P>* p, const ZMod<P>* q, int l);
};
using Ntt= NttSimd;
```

- `convolve_range` は、畳み込みの共通の口 ([convolve.hpp](convolve.md)) が呼ぶ関数です。`out[k - lo] = Σ_{i+j=k} a[i] b[j]` を書き、`a` と `b` が同じ配列なら 2 乗として求めます。巡回の長さは `max(hi, n + m - 1 - lo)` 以上の 2 冪です。作業用の配列は呼び出しの間で残すので、小さい畳み込みを何度も呼ぶ道具 (relaxed など) でも確保の費用がかかりません。
- `dft` は、長さ `n` (2 の冪) の配列を、1 の `n` 乗根での値に替えます。`idft` はその逆で、`1 / n` も掛けます。評価点の並びは核が決め、長さが同じならいつも同じです。割り算のように、積のほかの計算も評価点ごとにしたいときに使います。
- 積だけなら、次の節の `forward` と `inverse` のほうが速いです。

`ntt_friendly<P>` は、$P > 2$ が素数で、$P - 1$ が $2^{20}$ で割り切れることです (2^20 までの変換を約束します)。`ntt_friendly` でない素数、実行時の法 `ZMod<0>`、`ZMod` 以外の係数は、素朴な積 (`Naive`) に回します。

## 変換の使い回し

同じ列を何度も掛けるとき (多倍長整数の割り算の塊ごとの積、relaxed の畳み込み、FPS の Newton 法) は、変換を 1 回だけ作って使い回せます。どれも配列をその場で書き換えます。変換を持たない核でも同じ式で書きたいときは、[spectrum.hpp](spectrum.md) の `Spectrum` を使います。

```cpp
// b と as の各列は長さ l。積の次数が l 未満になるよう、0 で埋めてある
Ntt::forward(b.data(), l);                   // b の変換は 1 回だけ作る
for (std::vector<Z>& a : as) {
 Ntt::forward(a.data(), l);
 Ntt::mul(a.data(), a.data(), b.data(), l);  // a = a b (変換のまま)
 Ntt::inverse(a.data(), l);                  // 係数に戻す
}
```

- 長さ `l` は 2 の冪で、16 以上 (`graeffe` と `graeffe_up` は 128 以上)、$P - 1$ を割ることが要ります。結果は $\bmod x^l - 1$ の積で、`l` 次以上の項は折り返して足されます。
- 変換の中身は核の内部の表現で、1 点ごとの値ではありません。積の関数に渡すほかに、足し引きもできます。
- 長さ $2l$ の変換の前半は、同じ列を $x^l - 1$ で割った余りの、長さ $l$ の変換と同じです。列が $l$ 項以下なら、長さ $2l$ で作った変換を、長さ $l$ の積にもそのまま使えます。
- `inverse` に渡してよいのは、`mul`、`graeffe`、`graeffe_up` の結果と、その和だけです。`1 / l` に当たる倍率を積のときに掛けるので、`forward` の結果をそのまま渡しても元に戻りません。
- `mul<true>` は `dst += a b` です。積の和を 1 回の `inverse` にまとめられます。
- `times(a, b, l)` は、係数の `a` を `a b` の係数に替えます (`b` は変換)。`forward`、`mul`、`inverse` を続けて呼ぶのと同じ結果で、`zero` と `drop` はそれぞれ `forward` と `inverse` の `pad` です。区画ごとに 3 つを済ませるので、キャッシュに載らない長さでは別々に呼ぶより速くなります。
- `product(dst, a, b, l)` は、`dst` を `a b` の係数にします (`a` と `b` は変換)。`mul` と `inverse` を続けて呼ぶのと同じです。
- `product_sum(dst, a, b, terms, l)` は、`dst` を `a[0] b[0] + a[1] b[1] + ...` (`terms` 組) の係数にします。変換のまま足し合わせるので、逆変換は 1 回です。`dst` は `a[0]` や `b[0]` と同じでもかまいませんが、ほかとは重ならないようにしてください。
- `graeffe<par>(dst, a, b, l)` は、$a(x) b(-x)$ から次数の偶奇が `par` の項だけを取り、$x^{par}$ で割って $x^2$ を $x$ に替えた多項式の、長さ `l / 2` の変換を作ります。Bostan–Mori の 1 段に当たります。
- `graeffe_up(dst, p, q, l)` は $p(x^2) q(-x)$ です。`p` は長さ `l / 2` の変換、`q` と `dst` は長さ `l` の変換です。`graeffe` の転置で、[合成](../poly/compose.md)が使います。
- `forward` と `inverse` の `pad` に 2 の冪を渡すと、その bit より上の桁の段の計算が半分で済みます。`forward` では、添字の bit `pad` が立つ所がすべて 0 のときに渡せます (0 は呼ぶ側が入れておきます)。ただし `pad = l / 2` のときは後ろ半分を読まないので、0 を入れなくてかまいません。`inverse` では、そこを要らない所とみなすので、中身は不定になります。
- 核がこの口を持つかは、`convolve_internal::has_transform<Conv, K>` ([convolve.hpp](convolve.md)) で見分けられます。
- 部分積の木のように、積の結果をまた掛けていくときは、[ntt_double.hpp](ntt_double.md) の `doubling` と [ntt_tree.hpp](ntt_tree.md) の `halving` で、長さを倍や半分にした変換を作れます。8 本の多項式を並べて同時に回す積も、そこにあります。

## Codeforces の 64 KiB に収める

Codeforces のソースの上限は 64 KiB (65,536 バイト) です。次の表は、読むヘッダを全部展開し、コメントを落として空行を詰めたバイト数です。既定の核でも、合成の逆、多項式の根、多変数の畳み込み、多倍長整数のほかは上限に収まります。提出には入出力のヘッダと解答も入るので、足して超えるときはスカラーの核で回します。

| 読むもの | 既定 (AVX2) | スカラー |
| --- | ---: | ---: |
| 998244353 の畳み込み (`convolve.hpp`) | 45,580 | 25,734 |
| 任意の法の畳み込み (`crt.hpp`) | 52,252 | 34,788 |
| mod 2^64 の畳み込み (`mod2n.hpp`) | 53,674 | 36,206 |
| ワイルドカード一致 (`wildcard_pattern_matching.hpp`) | 46,710 | 26,813 |
| FPS の inv と exp (`fps.hpp`) | 63,178 | 49,989 |
| 合成の逆 (`compose_inv.hpp`) | 70,153 (超える) | 56,964 |
| 多項式の根 (`poly_roots.hpp`) | 66,546 (超える) | 46,700 |
| 多変数の畳み込み (`multivariate.hpp`) | 67,698 (超える) | 47,852 |
| 多倍長整数 (`BigInt.hpp`) | 72,672 (超える) | 55,292 |
| 多倍長整数 (`BinaryBigInt.hpp`) | 74,657 (超える) | 57,277 |
| 入出力 (`Scanner.hpp` と `Printer.hpp`) | 16,734 | なし |

スカラーの核の選び方は、道具によって 3 通りあります。

- `convolve.hpp`、`fps.hpp`、`poly_roots.hpp` は核を読まないので、`ntt.hpp` の代わりに `ntt_scalar.hpp` を読みます。
- `crt.hpp`、`mod2n.hpp`、`wildcard_pattern_matching.hpp` には、スカラーの入口があります ([crt_scalar.hpp](crt_scalar.md)、[mod2n_scalar.hpp](mod2n_scalar.md)、[wildcard_pattern_matching_scalar.hpp](../../../algo/count/string/wildcard_pattern_matching_scalar.md))。関数の名前と引数は同じです。
- `multivariate.hpp`、`BigInt.hpp`、`BinaryBigInt.hpp` は、先に `ntt_scalar.hpp` を読むとスカラーの核で回ります。

先に `ntt_scalar.hpp` を読む書き方は、`crt.hpp` などにも使えます。ただし提出用の展開 (`scripts/bundle.ts`) は、`#include` をプリプロセスの条件に関係なく展開します。使わない AVX2 の核が 1 ファイルに入らないよう、`--strip convolve/ntt.hpp --strip ntt_avx2` を付けて外してください。

表は `python3 scripts/bundle_size.py` で作り直せます。

## 既定の核

`ntt.hpp` を include すると、`ntt_friendly` な素数について既定の核になります。多素数の CRT の核 ([crt.hpp](crt.md)) と一緒に include したときは、`ntt_friendly` な素数では制約の付いた宣言が優先されて、こちらが既定になります。
