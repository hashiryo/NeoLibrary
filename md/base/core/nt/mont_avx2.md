---
title: 32 bit の法の Montgomery 還元の核 (線形代数の共通の部品)
documentation_of: ../../neo/base/core/nt/mont_avx2.hpp
---

[det](../../../algo/compute/linalg/det.md)、[inverse](../../../algo/compute/linalg/inverse.md)、[matrix_rank](../../../algo/compute/linalg/matrix_rank.md)、[pfaffian](../../../algo/compute/linalg/pfaffian.md)、[solve](../../../algo/compute/linalg/solve.md) が使う、32 bit の奇数の法の Montgomery 還元です。公開の名前ではありません。

```cpp
namespace mont_avx2_internal {
struct Mont {
 explicit Mont(unsigned m);
 [[gnu::always_inline]] __m256i redc(__m256i x) const;
};
[[gnu::always_inline]] inline __m128i pack_lo(__m256i x);
}
```

`Mont` は法 $M$ (奇数) から $R = 2^{32} \bmod M$ と $-M^{-1} \bmod 2^{32}$ を作ります。`redc` は 4 個の u64 (どれも $2^{63}$ 未満) を、$2^{32}$ の位を $R$ に掛けて畳んでから Montgomery の還元で $2^{-32}$ 倍し、$M$ 未満に直します。`pack_lo` は u64 の 4 個の下の 32 bit を u32 の 4 個に詰めます。SIMD の入口は [simd](../util/simd.md) で、x86 は `immintrin.h`、ほかは SIMDe を通します。

5 本のヘッダが同じ本文を持っていたので、ここに 1 つにまとめました。それぞれの内部の名前空間から `using mont_avx2_internal::Mont;` と `using mont_avx2_internal::pack_lo;` で使います。
