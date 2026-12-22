---
title: NTT の AVX2 の小道具
documentation_of: ../../neo/base/core/convolve/ntt_avx2_tools.hpp
---

[AVX2 の実装](ntt_avx2_impl.md)、[積の結果をまた掛けるための変換](ntt_double.md) と[それを使う木の変換](ntt_tree.md)、[多変数の畳み込み](multivariate.md)が使う、8 レーンの小さな部品です。提出から直接 include するものではありません。

```cpp
namespace neo_ntt_avx2_internal {
using u32= unsigned;
using u64= unsigned long long;
using V= __m256i;
struct abuf;                       // 作業の配列
u32* table_alloc(int n);           // ひねりの表の置き場
template <unsigned P> struct mc;   // Montgomery の定数 (P、2P、-P^{-1} mod 2^32、R、R^2)
template <unsigned P> u32 spow(u32 a, u64 e);
template <unsigned P> u32 groot();
template <unsigned P> constexpr u32 smul(u32 a, u32 b);
template <unsigned P> u32 smont(u32 a);
template <unsigned P> V vsplat(u32 x);
template <unsigned P> V vload(const u32* p);
template <unsigned P> void vstore(u32* p, V x);
template <unsigned P> V vplus(V x, V y);
template <unsigned P> V vdiff(V x, V y);
template <unsigned P> V vlow(V x);
template <unsigned P> V vcanon(V x);
template <unsigned P> V vmul(V x, V w);
template <unsigned P> V vmuls(V x, V w);
template <unsigned P> V vpmulld(V a, V b);
struct factor;                     // 定数と、その Shoup の商の組
template <unsigned P> factor splat(u32 w);
template <unsigned P, bool lanes= false> V vscale(V x, const factor& c);
template <unsigned P> u32 inv_n_scalar(int n);
}
```

- `abuf` は 64 byte 境界にそろえた、0 で埋めない `u32` の配列です。1 MB 以上のときは 2 MB 境界に置いて huge page を頼みます ([alloc.hpp](../util/alloc.md))。
- `table_alloc(n)` は、作ったら最後まで残す表の領域を `n` 個分切り出します。最初に 64 KB を取り、足りなくなったら 2 MB ずつ足します。小さい畳み込みだけの提出で大きな領域を取らず、大きい畳み込みではページの割り当ての回数を減らすためです。
- `smul` はスカラーの Montgomery の積 ($R = 2^{32}$)、`smont` はふつうの値を Montgomery の表現に直すもので、`mc<P>` の定数を使います。
- `vmul` と `vmuls` は、`mul_epu32` を 2 本と `blend` で 8 レーンの Montgomery の積を組みます。`vmuls` は、掛ける数が 8 レーンとも同じときに使います。
- `vscale` は、定数を Shoup の方法で掛けます。商 $\lfloor w \cdot 2^{32} / P \rfloor$ を前もって持つので、還元が掛け算 3 回で済みます。`splat` が、8 レーンとも同じ定数の `factor` を作ります。`lanes` を立てると、定数がレーンごとに違ってもかまいません。
- `vpmulld` は、32 bit の下位だけの積です。SIMDe の `_mm256_mullo_epi32` は符号つきで掛けて UBSan に鳴るので、SIMDe では符号なしの関数を呼びます。
- `vlow` は 4P 未満の値を 2P 未満に、`vcanon` は 2P 未満の値を P 未満に落とします。
- `inv_n_scalar(n)` は $n^{-1} \bmod P$ (`n` は 2 の冪) です。一度求めた値は残します。

このヘッダは [ntt_common.hpp](ntt_common.md) と [simd.hpp](../util/simd.md) を読みます。x86 は `<immintrin.h>`、ほかは SIMDe で同じソースが通ります。
