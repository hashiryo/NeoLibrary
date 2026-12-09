---
title: NTT の核の共通部
documentation_of: ../../neo/base/core/convolve/ntt_common.hpp
---

単独の NTT の核の共通部です。核のヘッダ ([ntt_simd.hpp](ntt_simd.md)、[ntt_scalar.hpp](ntt_scalar.md)) が、このヘッダと実装を読んで、既定の核になる型と `default_kernel`、`default_ntt` を置きます。使う側はこのヘッダを直接読むこともできます ([poly_roots](../../../algo/compute/poly/poly_roots.md) など、核をテンプレート引数で受ける道具)。

## 1 つの翻訳単位に核は 1 本

核どうしは実装の関数の名前が同じ (`ntt_internal::dft_impl` など) なので、1 つの翻訳単位に 2 本は置けません。核のヘッダは、このヘッダが置く印 `NEO_NTT_KERNEL` を見て、2 本目を include すると次のエラーで止まります。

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
template <unsigned P> void even_dft_impl(ZMod<P>* a, int n);
template <unsigned P> void odd_dft_impl(ZMod<P>* a, int n);
template <class K> struct static_ntt_mod;  // ZMod<P> で ntt_friendly<P> なら true_type、mod を持つ
template <class K> struct NttTransform;
template <class K> struct default_ntt;  // 核のヘッダが ZMod<P> の特殊化を置く (::type が既定の核)
}
```

`even_dft_impl` と `odd_dft_impl` は、長さ $n$ の変換から、偶数次の部分と奇数次の部分の長さ $n/2$ の変換を `a[0..n/2)` に作ります。段の並びが 4 進の桁の逆なので、対になる評価点は隣どうしではありません。段の並びに依らないよう、ふつうの値のまま `u64` の剰余で書いていて、AVX2 の実装も同じものを使います。

`NttTransform<K>` は、長さ `l` の変換を核の内部の表現のまま持つ型です。`data[i]` (`i < len`) に $i$ 番目の評価点の値が入ります。並びと値の表現は核が決め、外からは読みません。

`default_ntt<K>` は、`::type` が既定の核になる型です。核を include していないと、`typename default_ntt<K>::type` を引くところで不完全な型のエラーになります。[poly_roots](../../../algo/compute/poly/poly_roots.md) がテンプレート引数の既定に使っています。
