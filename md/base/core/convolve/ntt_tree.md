---
title: 積の結果をまた掛けるための変換
documentation_of: ../../neo/base/core/convolve/ntt_tree.hpp
---

部分積の木のように、積の結果をまた掛けていく計算のために、[単独の NTT の核](ntt.md) の変換に足す関数です。[多項式の列の積](../poly/poly_product.md)、[点の部分積木](../poly/point_tree.md) (多点評価、補間、Newton 基底)、[線形漸化式の第 k 項](../../../algo/compute/poly/linear_recurrence.md)が使います。

```cpp
template <class Kern> struct NttTree: NttDouble<Kern> {  // Kern は NttSimd か NttScalar
 static constexpr int LANES;            // NttSimd は 8、NttScalar は 1
 template <int W= 1, bool add= false, unsigned P> static void mul(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l);
 template <int W, unsigned P> static void range(const ZMod<P>* a, int n, const ZMod<P>* b, int m, int lo, int hi, ZMod<P>* out);
 template <unsigned P> static void halving(ZMod<P>* out, ZMod<P>* c, int l);
};
```

長さ `l` は 16 以上の 2 の冪です。変換の口を持たない核 (多素数の CRT など) では使えません。

長さを倍にした変換を作る `lift`、`forward_upper`、`doubling` は、[NttDouble](ntt_double.md) から受け継ぎます。

核のヘッダに入れていないのは、使わない道具の、1 ファイルに展開した大きさを増やさないためです。

## 長さを半分にした変換を作る

`halving(out, c, l)` は `doubling` の転置です。長さ $2l$ の積の結果 `c` の、$l$ 次から $2l - 1$ 次の係数を $0$ 次から詰めた多項式の、長さ `l` の変換を `out` に作ります。$2l$ が $P - 1$ を割ることも要ります。求める多項式は、$x^l - 1$ で割った余りと $x^l + 1$ で割った余りの差の半分なので、後半だけを作り直して前半から引きます。`inverse` と `forward` を続けると長さ `l` の変換 3 本分の計算になるところが、2 本分で済みます。

## 多項式を並べて同時に回す

核の変換は、続いた `LANES` 個の係数を 1 つとみなした DFT です。そこで、`LANES` 本の多項式の $i$ 次の係数を続けて置くと、`forward` などのどの変換も、`LANES` 本を同時に変換する関数としてそのまま使えます。長さ `l` には、係数の数の `LANES` 倍を渡します。

並べたときに変わるのは積だけです。`mul`、`range`、`doubling` のテンプレート引数 `W` を `LANES` にしてください (ふつうの列なら 1 です)。

- `mul<LANES>` は、ベクトルごとの積になります。葉ごとに 8 項どうしを掛けるふつうの `mul` より軽い計算です。
- `range<LANES>(a, n, b, m, lo, hi, out)` は、係数どうしの積の `lo` 次から `hi - 1` 次を学校式で求めます。次数の小さい節の積が、8 本ずつベクトルで回ります。`n` と `m` は 64 以下です。`range<1>` は核の `convolve_range` と同じです。

同じ形の部分木が `LANES` 個あれば、並べて回すことで、変換の長さが足りない小さい節もベクトルのまま計算できます。
