---
title: 合成の段の計算
documentation_of: ../../neo/base/core/convolve/ntt_compose.hpp
---

[合成と power projection](../poly/compose.md) で、x の幅を半分ずつにしていく段を、続けて回す関数です。2 変数の多項式は、x の幅を $h$ として、$x^i y^j$ の係数を添字 $2 h j + i$ に置いた 1 本の配列で持ちます。

```cpp
template <class Kern> struct NttCompose {  // Kern は NttSimd か NttScalar
 template <unsigned P> static void descend(ZMod<P>* q, ZMod<P>* p, int l, int h, int bottom, ZMod<P>* work, ZMod<P>* out = nullptr);
 template <unsigned P> static ZMod<P>* ascend(ZMod<P>* a, ZMod<P>*& work, const ZMod<P>* q, int l, int h, int bottom);
};
```

- `descend(q, p, l, h, bottom, work, out)` は、幅 $h$ の分母 $Q$ と分子 $P$ を、幅 `bottom` の分母と分子に替えます。1 段で、$Q$ は $Q(x, y)\, Q(-x, y)$ の x について偶数次の項になります。$P$ は $P(x, y)\, Q(-x, y)$ の奇数次の項です。x の幅は半分に、y の次数は 2 倍になります。
  - `q` と `p` は長さ `l` で、結果は前半の `l / 2` 個です。`p` は `nullptr` でもかまいません。分母の行 0 ($y^0$ の係数) は 1 であることが要ります。
  - `out` を渡すと、分母の変換を段ごとに `q`、`q + l`、`q + 2 l`、… に残し、最後の分母を `out` に置きます。
- `ascend(a, work, q, l, h, bottom)` は、その転置です。`a` の先頭に置いた幅 `bottom` の $P$ (長さ `l / 2`) から、1 段ごとに $P(x^2, y)\, Q(-x, y)$ の y の上半分を取り、幅 $h$ の $P$ がある場所を返します。`q` は、`descend` が残した分母の変換のうち、幅 $h$ の段のものです。戻るとき、`work` は `a` と `work` のうち空いているほうの領域を指します。
- `work` と `a` は、それぞれ `l` 個の領域です。長さ `l` は 128 以上の 2 の冪で、$P - 1$ を割ることが要ります。

行と行の間の使わない所 (添字の bit $h$ が立つ所) は読まないので、呼ぶ前に 0 を入れておく必要はありません。

## 段の間で係数に戻さない

1 段を素直に回すと、変換、積、逆変換のあとに x の幅を切り詰め、次の段でまた変換します。AVX2 の核で長さ `l` が 4096 以上のときは、積の変換から次の段の変換を直に作ります。

1. 長さ $l$ の変換の前半は、y の評価点が 1 段前の積と同じです。切り詰めは x だけの話なので、y の評価点ごとに、x の多項式だけを係数に戻し、後ろ半分を捨てて、また変換すれば済みます。
2. 後半は y の評価点が違うので、1 で残した係数を y について戻し、新しい評価点で評価し直します。

係数に戻してから変換し直すと、y についての計算が 3 回分 (逆変換、変換の前半、後半) 要りますが、この方法では 2 回分になります。`ascend` は、これを転置したものです。

後半のために残す係数は、使う半分だけを詰めて持つので、読み書きする量も減ります。長さ $2^{17}$ の power projection では、命令の数が 12%、L2 (1 MB の 8-way とした模擬) を外す回数が 3 割減りました。合成では命令の数が 8% 減りました。
