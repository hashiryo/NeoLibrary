---
title: NTT の AVX2 の小道具
documentation_of: ../../neo/base/core/convolve/ntt_avx2_tools.hpp
---

[AVX2 の実装](ntt_avx2_impl.md) と [多変数の畳み込み](multivariate.md) が使う、8 レーンの小さな部品です。提出から直接 include するものではありません。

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
template <unsigned P> V vmult(V x, V w, V wi);
template <unsigned P> V vmults(V x, V w, V wi);
}
```

- `abuf` は 64 byte 境界にそろえた、0 で埋めない `u32` の配列です。1 MB 以上のときは 2 MB 境界に置いて huge page を頼みます ([alloc.hpp](../util/alloc.md))。
- `table_alloc(n)` は、作ったら最後まで残す表の領域を `n` 個分切り出します。最初に 64 KB を取り、足りなくなったら 2 MB ずつ足します。小さい畳み込みだけの提出で大きな領域を取らず、大きい畳み込みではページの割り当ての回数を減らすためです。
- 値は Montgomery の表現 ($R = 2^{32}$) で持ちます。`smul` はスカラーの Montgomery の積、`smont` はふつうの値を Montgomery に直すもので、`mc<P>` の定数を使います。
- `vmul` と `vmuls` は、`mul_epu32` を 2 本と `blend` で 8 レーンの Montgomery の積を組みます。`vmult` と `vmults` は、ひねりの表に $w \cdot (-P^{-1}) \bmod 2^{32}$ も持たせて、商を `vpmulld` 1 命令で作る形です。
- SIMDe の `mullo` は符号付きで掛けて UBSan に鳴るので、x86 以外では `vmult` と `vmults` を `vmul` と `vmuls` の道に替えます。この分岐は `__x86_64__` で決めます。
- `vlow` は 4P 未満の値を 2P 未満に、`vcanon` は 2P 未満の値を P 未満に落とします。

このヘッダは [ntt_common.hpp](ntt_common.md) と [simd.hpp](../util/simd.md) を読みます。x86 は `<immintrin.h>`、ほかは SIMDe で同じソースが通ります。
