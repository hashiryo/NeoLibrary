---
title: 変換を使い回す積の作業場
documentation_of: ../../neo/base/core/convolve/spectrum.hpp
---

同じ列を何度も掛ける道具 ([FPS の Newton 法](../poly/fps.md)、[多点評価と補間](../poly/multipoint.md) など) が、列の変換を覚えておくための作業場です。核が変換の口を持てば ([convolve.hpp](convolve.md) の `has_transform`) 列の変換を覚え、持たなければ列そのものを覚えて、積のたびに `convolve_range` を呼びます。使う側はどちらの核でも同じ式で書けます。

```cpp
template <class Conv, class K> class Spectrum {
public:
 void assign(const K* a, int n, int l);
 const K* times(const K* a, int n, const Spectrum& b, int l, int lo, int hi);
 const K* product(const Spectrum& a, const Spectrum& b, int l, int lo, int hi);
 const K* product_sum(const Spectrum& a, const Spectrum& b, const Spectrum& c, const Spectrum& d, int l, int lo, int hi);
 template <class F> const K* product_above(const Spectrum& a, const Spectrum& b, int l, int hi, const F& known);
};
```

- `assign(a, n, l)`: `a[0..n)` を、長さ `l` 以下の積に使えるようにします ($n \le l$)。
- `times(a, n, b, l, lo, hi)`: 作業場の中身を、`a[0..n)` と `b` の積の係数に替えます。
- `product(a, b, l, lo, hi)`: 作業場の中身を、`a` と `b` の積の係数に替えます。自分が `a` や `b` でもかまいません。
- `product_sum(a, b, c, d, l, lo, hi)`: 作業場の中身を、$ab + cd$ の係数に替えます。逆変換は 1 回で済みます。自分が `c` や `d` であってはいけません。
- `product_above(a, b, l, hi, known)`: `a` と `b` の積の `[l, hi)` 次の係数 ($hi \le 2l$) を、長さ `l` の積で求めます。`[0, l)` 次の係数が `known(0)`, `known(1)`, ... だと分かっているときに使い、折り返した分を引きます。

積は $\bmod x^l - 1$ の巡回の積で、長さ `l` は 2 の冪で 16 以上です。積の関数は `lo` 次の係数の位置を返し、正しいのは `[lo, hi)` 次だけです。`l` 次以上の項が折り返して `[lo, hi)` に重ならないことは、使う側が保ちます。返した位置は、作業場を次に書き換えるまで読めます。`assign` と `times` の `a` には、この作業場が返した位置を渡してもかまいません。

長さ $2l$ で作った変換は、列が $l$ 項以下なら長さ $l$ の積にもそのまま使えます ([ntt.md](ntt.md) の「変換の使い回し」)。`product_above` はこれを使い、長さ $2l$ で覚えた列を長さ $l$ の積に回します。

`Conv` は畳み込みの核で、`convolve_internal::Auto` を渡すと `K` の既定の核になります ([convolve.hpp](convolve.md) の `kernel_t`)。
