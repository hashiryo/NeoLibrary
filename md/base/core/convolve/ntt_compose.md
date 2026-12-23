---
title: 合成の段の計算
documentation_of: ../../neo/base/core/convolve/ntt_compose.hpp
---

[合成](../poly/compose.md) の 1 段で要る、入力の変換、$a(x) b(-x)$ の形の積 ([ntt_graeffe.hpp](ntt_graeffe.md))、逆変換を、区画ごとに続けて済ませる関数です。別々に呼ぶと、キャッシュに載らない長さでは、同じ配列をメモリから何度も読み直すことになります。

```cpp
template <class Kern> struct NttCompose {  // Kern は NttSimd か NttScalar
 template <unsigned P> static void halve(ZMod<P>* dst, ZMod<P>* q, int l, int zero, int drop, ZMod<P>* p = nullptr);
 template <unsigned P> static void raise(ZMod<P>* dst, ZMod<P>* p, const ZMod<P>* q, int l, int zero, int drop);
};
```

- `halve(dst, q, l, zero, drop, p)` は、係数の `q` (長さ `l`) を変換に替え、`dst` を `graeffe<0>(q, q)` の係数 (長さ `l / 2`) にします。`dst` は `q` と同じでもかまいませんが、そのときは `q` の変換は残りません。`p` を渡すと、`p` も変換に替えてから、`p` を `graeffe<1>(p, q)` の係数にします。
- `raise(dst, p, q, l, zero, drop)` は、係数の `p` (長さ `l / 2`) を変換に替え、`dst` を `graeffe_up(p, q)` の係数にします。`q` は長さ `l` の変換です。正しいのは `dst` の後ろ半分だけです。
- 長さ `l` は 128 以上の 2 の冪で、$P - 1$ を割ることが要ります。`zero` と `drop` は `l / 4` 以下の 2 の冪です。

## 使わない所を読み書きしない

2 変数の多項式は、幅 $h$ の行を $2h$ ごとに置いて 1 本に並べるので、配列の半分は 0 を置くための場所です。

- 入力の、添字の bit `zero` が立つ所は 0 とみなし、中身を読みません。`halve` では、後ろ半分も、先頭の `zero` 個のほかを 0 とみなします。呼ぶ前に 0 を入れておく必要はありません。
- 出力の、添字の bit `drop` が立つ所は要らないとみなすので、中身は不定になります。

長さ $2^{17}$ の合成で、L2 (1 MB の 8-way とした模擬) を外す回数は、変換と積を別々に呼び、段ごとに 0 を入れ直していたときの 6 割になりました。
