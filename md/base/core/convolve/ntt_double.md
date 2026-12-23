---
title: 長さを倍にした変換
documentation_of: ../../neo/base/core/convolve/ntt_double.hpp
---

積の結果をまた掛ける計算のために、[単独の NTT の核](ntt.md) の変換に足す関数です。[変換を使い回す積の作業場](spectrum.md) ([形式的冪級数](../poly/fps.md))、[木のための変換](ntt_tree.md)、[多項式の根](../../../algo/compute/poly/poly_roots.md) の Graeffe の段が使います。

```cpp
template <class Kern> struct NttDouble {  // Kern は NttSimd か NttScalar
 template <unsigned P> static void lift(ZMod<P>* dst, const ZMod<P>* src, int l);
 template <unsigned P> static void forward_upper(ZMod<P>* dst, const ZMod<P>* src, int l);
 template <int W= 1, unsigned P> static void doubling(ZMod<P>* out, ZMod<P>* c, int l, const ZMod<P>* top= nullptr);
};
```

長さ `l` は 16 以上の 2 の冪で、$2l$ が $P - 1$ を割ることが要ります。変換の口を持たない核 (多素数の CRT など) では使えません。

核のヘッダに入れていないのは、使わない道具の、1 ファイルに展開した大きさを増やさないためです。

## 長さを倍にした変換を作る

長さ $2l$ の変換は、前半が $x^l - 1$ で割った余りの変換で、後半が $x^l + 1$ で割った余りの変換です。前半が手元にあれば、係数に戻して作り直すのは後半だけで済みます。

- `doubling(out, c, l, top)` は、長さ `l` の積の結果 `c` (核の `mul` や `graeffe` の結果) から、その多項式の長さ $2l$ の変換を `out` に作ります。前半は `c` そのもの (倍率だけ直したもの) で、後半は `c` を係数に戻してから作ります。`inverse` と `forward` を続けると長さ `l` の変換 3 本分の計算になるところが、2 本分で済みます。
  - 多項式の次数は $l$ 以下であることが要ります。$x^l$ の係数を `top` に渡すと、`c` の $x^0$ に折り返している分も直します。`null` なら 0 とみなします。
  - `c` は $l$ 次未満の係数になるので、変換と係数の両方が要るときにも使えます。`c` に `out + l` を渡してもかまいません (そのときは残りません)。
  - `W` は、多項式を並べて置いたときの本数です ([ntt_tree.md](ntt_tree.md) の「多項式を並べて同時に回す」)。
- `forward_upper(dst, src, l)` は、係数から長さ $2l$ の変換の後半だけを作ります。
- `lift(dst, src, l)` は、積の結果を `forward` の結果と同じ倍率に直します (積の結果は、変換の積を $l$ / `LANES` で割ったものです)。
