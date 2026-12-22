---
title: NTT の核の共通部
documentation_of: ../../neo/base/core/convolve/ntt_common.hpp
---

単独の NTT の核の共通部です。核のヘッダ ([ntt_simd.hpp](ntt_simd.md)、[ntt_scalar.hpp](ntt_scalar.md)) が、このヘッダと実装を読んで、核の型と `default_kernel`、`default_ntt` を置きます。使う側はこのヘッダを直接読むこともできます ([poly_roots](../../../algo/compute/poly/poly_roots.md) など、核をテンプレート引数で受ける道具)。

## 1 つの翻訳単位に核は 1 本

核は `default_kernel` と `default_ntt` を同じ名前で置くので、1 つの翻訳単位に 2 本は置けません。核のヘッダは、このヘッダが置く印 `NEO_NTT_KERNEL` を見て、2 本目を include すると次のエラーで止まります。

```text
NTT の核は 1 つの翻訳単位に 1 本だけ include してください
```

核どうしを比べたいときは、提出 (翻訳単位) を分けます。procon-judge は提出ごとに測るので、それで足ります。

## 共通部に置くもの

```cpp
namespace ntt_internal {
template <unsigned P> constexpr bool ntt_friendly;  // P > 2 が素数で、P - 1 が 2^20 で割り切れる
template <unsigned P> ZMod<P> pow_mod(ZMod<P> a, unsigned long long e);
template <unsigned P> const ZMod<P>& primitive_root();
template <class K> struct static_ntt_mod;  // ZMod<P> で ntt_friendly<P> なら true_type、mod を持つ
template <class Impl> struct Kernel;       // 核の口。Impl は実装 (Avx2 か Scalar)
template <class K> struct default_ntt;     // 核のヘッダが ZMod<P> の特殊化を置く (::type が既定の核)
}
```

`Kernel<Impl>` は、核の口をまとめた型です。長さと法の検査と、小さい積を `Naive` に回す判断をここで行い、計算は `Impl` に任せます。関数の説明は [ntt.md](ntt.md) にあります。実装を足すときは、`Impl` に次の関数を用意します。

```cpp
struct Impl {
 static constexpr int LANES;  // 変換が 1 つとみなす、続いた係数の数 (Avx2 は 8、Scalar は 1)
 template <unsigned P> static void convolve(const ZMod<P>* a, int n, const ZMod<P>* b, int m, int lo, int hi, int l, ZMod<P>* out);
 template <bool inv, unsigned P> static void walk(ZMod<P>* a, int l, int pad);  // forward と inverse
 template <bool inv, unsigned P> static void dft(ZMod<P>* a, int n);            // dft と idft
 template <bool add, unsigned P> static void mul(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l);
 template <bool fwd, unsigned P> static void product(ZMod<P>* dst, const ZMod<P>* const* a, const ZMod<P>* const* b, int terms, int l, int zero, int drop);  // times と product と product_sum
 template <int par, unsigned P> static void graeffe(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l);
 template <unsigned P> static void graeffe_up(ZMod<P>* dst, const ZMod<P>* p, const ZMod<P>* q, int l);
};
```

変換は、続いた `LANES` 個の係数を 1 つとみなした、長さ $l$ / `LANES` の DFT です。`mul`、`product`、`graeffe`、`graeffe_up` は、変換の積を結果の長さ / `LANES` で割ったものを書きます。逆変換の段が残す倍率を、ここで消しておくためです。

どちらの実装も、変換の並びは番号の 2 進の桁を逆にした順です。そのため次の 2 つが成り立ち、`graeffe` などの実装と、使う側の変換の使い回しがこれに頼っています。

- 位置 $2k$ と $2k + 1$ の評価点 (AVX2 の実装では葉の重み) は $z$ と $-z$ の対になり、長さ半分の変換の位置 $k$ には $z^2$ が来ます。
- 長さ $2l$ の変換の前半は、同じ列を $x^l - 1$ で割った余りの、長さ $l$ の変換と同じです。列が $l$ 項以下なら、余りは列そのものです。後半は $x^l + 1$ で割った余りの変換で、[ntt_double.hpp](ntt_double.md) と [ntt_tree.hpp](ntt_tree.md) がこれを使います。

`default_ntt<K>` は、`::type` が既定の核になる型です。核を include していないと、`typename default_ntt<K>::type` を引くところで不完全な型のエラーになります。[poly_roots](../../../algo/compute/poly/poly_roots.md) がテンプレート引数の既定に使っています。
