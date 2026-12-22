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
int pair_index(int n, int k);
int pair_gap(int n);
template <class K> struct static_ntt_mod;  // ZMod<P> で ntt_friendly<P> なら true_type、mod を持つ
template <class Impl> struct Kernel;       // 核の口。Impl は実装 (Avx2 か Scalar)
template <class K> struct default_ntt;     // 核のヘッダが ZMod<P> の特殊化を置く (::type が既定の核)
}
```

`Kernel<Impl>` は、核の口をまとめた型です。長さと法の検査と、小さい積を `Naive` に回す判断をここで行い、計算は `Impl` に任せます。関数の説明は [ntt.md](ntt.md) にあります。実装を足すときは、`Impl` に次の関数を用意します。

```cpp
struct Impl {
 template <unsigned P> static void convolve(const ZMod<P>* a, int n, const ZMod<P>* b, int m, int lo, int hi, int l, ZMod<P>* out);
 template <bool inv, unsigned P> static void walk(ZMod<P>* a, int l, int pad);  // forward と inverse
 template <bool inv, unsigned P> static void dft(ZMod<P>* a, int n);            // dft と idft
 template <bool add, unsigned P> static void mul(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l);
 template <int par, unsigned P> static void graeffe(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l);
 template <unsigned P> static void graeffe_up(ZMod<P>* dst, const ZMod<P>* p, const ZMod<P>* q, int l);
};
```

`pair_index` と `pair_gap` は、評価点が $z$ と $-z$ の 2 つを対にするための番号です。どちらの実装も変換の並びは番号の桁の逆順 (4 進で、2 の指数が奇数なら最下位だけ 2 進) で、対 $k$ の $z$ の位置が `pair_index(n, k)`、$-z$ の位置がその `pair_gap(n)` 先です。長さ $n / 2$ の変換では、対 $k$ が位置 $k$ に来ます。

`default_ntt<K>` は、`::type` が既定の核になる型です。核を include していないと、`typename default_ntt<K>::type` を引くところで不完全な型のエラーになります。[poly_roots](../../../algo/compute/poly/poly_roots.md) がテンプレート引数の既定に使っています。
