---
title: a(x) b(-x) の形の積を変換のまま取る
documentation_of: ../../neo/base/core/convolve/ntt_graeffe.hpp
---

$a(x) b(-x)$ の偶数次か奇数次の項だけを、[単独の NTT の核](ntt.md) の変換のまま取る関数です。[線形漸化式の第 k 項](../../../algo/compute/poly/linear_recurrence.md) (Bostan–Mori の 1 段)、[多項式の根](../../../algo/compute/poly/poly_roots.md)、[合成](../poly/compose.md)が使います。

```cpp
template <class Kern> struct NttGraeffe {  // Kern は NttSimd か NttScalar
 template <int par, unsigned P> static void graeffe(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l);
 template <unsigned P> static void graeffe_up(ZMod<P>* dst, const ZMod<P>* p, const ZMod<P>* q, int l);
};
```

- `graeffe<par>(dst, a, b, l)` は、$a(x) b(-x)$ から次数の偶奇が `par` の項だけを取り、$x^{par}$ で割って $x^2$ を $x$ に替えた多項式の、長さ `l / 2` の変換を作ります。`a` と `b` は長さ `l` の変換です。
- `graeffe_up(dst, p, q, l)` は $p(x^2) q(-x)$ です。`p` は長さ `l / 2` の変換、`q` と `dst` は長さ `l` の変換です。`graeffe` の転置に当たります。
- 長さ `l` は 128 以上の 2 の冪で、$P - 1$ を割ることが要ります。結果は核の `mul` と同じ倍率なので、核の `inverse` にそのまま渡せます。
- 変換の口を持たない核 (多素数の CRT など) では使えません。

核のヘッダに入れていないのは、使わない道具の、1 ファイルに展開した大きさを増やさないためです。

## 葉のまま積を取る

AVX2 の核の変換は、多項式を $x^8 - w$ で割った余り (葉) の所で止まっています ([ntt_avx2_impl.md](ntt_avx2_impl.md))。$x$ を $-x$ に替えても、葉の法 $x^8 - w$ は変わりません。そのため $a(x) b(-x)$ の積も、係数の符号を替えるだけで葉ごとに求まります。`graeffe` は、重みが $w$ と $-w$ の葉を対にして、偶数次か奇数次だけを取った結果を長さ半分の変換の葉 1 つにまとめます。`graeffe_up` はその逆の向きです。
