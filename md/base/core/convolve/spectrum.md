---
title: 変換を使い回す積の作業場
documentation_of: ../../neo/base/core/convolve/spectrum.hpp
---

同じ列を何度も掛ける道具 ([形式的冪級数](../poly/fps.md) の Newton 法など) が、列の変換を覚えておくための作業場です。核が変換の口を持てば ([convolve.hpp](convolve.md) の `has_transform`) 列の変換を覚え、持たなければ列そのものを覚えて、積のたびに `convolve_range` を呼びます。使う側はどちらの核でも同じ式で書けます。

```cpp
template <class Conv, class K> class Spectrum {
public:
 static constexpr bool TRANS;  // 核が変換の口を持つか
 class Area {                  // 長さ l の区画 count 個
 public:
  Area(int l, int count);
  Spectrum operator[](int i);
 };
 explicit Spectrum(K* v);
 K* data() const;
 void assign(const K* a, int len, int l);
 void extend(const K* a, int l);
 const K* times(const K* a, int len, const Spectrum& b, int l, int lo, int hi);
 const K* product(const Spectrum& a, const Spectrum& b, int l, int lo, int hi);
 const K* cyclic(const Spectrum& a, const Spectrum& b, int l, int hi);
 const K* relay(const K* a, const Spectrum& b, const Spectrum& c, int l, int hi);
 template <bool ADD= false> void mul(const Spectrum& a, const Spectrum& b, int l);  // TRANS のときだけ
 const K* inverse(int l, int lo, int hi);                                          // TRANS のときだけ
};
```

領域は `Area` が最初に 1 回だけ取り、`Spectrum` はその区画を指します。段ごとに領域を取り直すと、新しいページに初めて触る費用が計算の 2 割を超えるためです。

列を覚える関数は次の 2 つです。

- `assign(a, len, l)`: `a[0..len)` を、長さ `l` 以下の積に使えるようにします ($len \le l$)。
- `extend(a, l)`: `a[0..l)` の長さ `l` の変換を覚えているときに、長さ $2l$ の変換に伸ばします。

積の関数は、区画の中身を積の係数に替え、`lo` 次の係数の位置を返します。正しいのは `[lo, hi)` 次だけで、区画を次に書き換えるまで読めます。積はどれも $\bmod x^l - 1$ の巡回の積で、長さ `l` は 2 の冪で 16 以上です。

- `times(a, len, b, l, lo, hi)`: `a[0..len)` と `b` の積です。
- `product(a, b, l, lo, hi)`: `a` と `b` の積です。自分が `a` や `b` でもかまいません。
- `cyclic(a, b, l, hi)`: `a` と `b` の積の先頭 `hi` 項で、$l$ 次以上の項が折り返した分も足します。
- `relay(a, b, c, l, hi)`: `a[0..l)` と `b` の積を $x^l - 1$ で割った余りに、`c` を掛けた積の先頭 `hi` 項 ($hi \le l$) です。`b` は長さ `l`、`c` は長さ $2l$ で覚えたものを渡します。区画は $2l$ 個要ります。途中の余りを係数に戻して変換し直すところを、[長さを倍にする変換](ntt_double.md) で済ませます。

`times` と `product` では、$l$ 次以上の項が折り返して `[lo, hi)` に重ならないことを、使う側が保ちます。`assign` と `times` の `a` には、この区画の中の位置を渡してもかまいません。

核が変換の口を持つときは、変換のまま積を足し合わせることもできます。`mul<ADD>(a, b, l)` で積を入れ (`ADD` なら足し)、最後に `inverse(l, lo, hi)` で 1 回だけ係数に戻します。

長さ $2l$ で作った変換は、列が $l$ 項以下なら長さ $l$ の積にもそのまま使えます ([ntt.md](ntt.md) の「変換の使い回し」)。

`Conv` は畳み込みの核で、`convolve_internal::Auto` を渡すと `K` の既定の核になります ([convolve.hpp](convolve.md) の `kernel_t`)。
