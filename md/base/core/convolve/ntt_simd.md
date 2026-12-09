---
title: NTT の核 (AVX2)
documentation_of: ../../neo/base/core/convolve/ntt_simd.hpp
---

単独の NTT の核の 1 つで、8 レーンの AVX2 の実装です。x86 は `<immintrin.h>`、ほかの処理系は SIMDe を通して、同じソースが動きます。このヘッダを include すると、その翻訳単位の既定の核になります。

```cpp
#include "neo/base/core/convolve/ntt_simd.hpp"
std::vector<ZMod<998244353>> c= convolve(a, b);        // NttSimd が既定になる
std::vector<ZMod<998244353>> d= convolve<NttSimd>(a, b);
```

口は `struct Ntt` ([ntt.hpp](ntt.md) の `Ntt`) と同じです。

```cpp
struct NttSimd {
 template <class K> using Transform= ntt_internal::NttTransform<K>;
 template <class K> static void convolve_range(const K* a, int n, const K* b, int m, int lo, int hi, K* out);
 template <unsigned P> requires ntt_friendly<P> static void dft(ZMod<P>* a, int n);
 template <unsigned P> requires ntt_friendly<P> static void idft(ZMod<P>* a, int n);
 template <unsigned P> requires ntt_friendly<P> static void dft_doubling(ZMod<P>* a, int n);
 template <unsigned P> requires ntt_friendly<P> static void even_dft(ZMod<P>* a, int n);
 template <unsigned P> requires ntt_friendly<P> static void odd_dft(ZMod<P>* a, int n);
 template <unsigned P> requires ntt_friendly<P> static void forward(const ZMod<P>* a, int n, int l, ntt_internal::NttTransform<ZMod<P>>& t);
 template <unsigned P> requires ntt_friendly<P> static void pointwise_mul(ntt_internal::NttTransform<ZMod<P>>& dst, const ntt_internal::NttTransform<ZMod<P>>& a, const ntt_internal::NttTransform<ZMod<P>>& b);
 template <unsigned P> requires ntt_friendly<P> static void pointwise_mul_add(ntt_internal::NttTransform<ZMod<P>>& dst, const ntt_internal::NttTransform<ZMod<P>>& a, const ntt_internal::NttTransform<ZMod<P>>& b);
 template <unsigned P> requires ntt_friendly<P> static void pointwise_add(ntt_internal::NttTransform<ZMod<P>>& dst, const ntt_internal::NttTransform<ZMod<P>>& a);
 template <unsigned P> requires ntt_friendly<P> static void inverse(const ntt_internal::NttTransform<ZMod<P>>& t, ZMod<P>* out);
};
```

既定の核の型として `ntt_internal::default_ntt<ZMod<P>>::type` が `NttSimd` になり、`default_kernel(const ZMod<P>*)` の宣言もこのヘッダが置きます。

1 つの翻訳単位に include する核は 1 本だけです。スカラーの核 ([ntt_scalar.hpp](ntt_scalar.md)) と一緒に include すると、[ntt_common.hpp](ntt_common.md) の印の検査でエラーになります。速さはスカラーの核より速く、閉包は大きいので、Codeforces の 64 KB に収めたいときはスカラーの核を選びます。大きさの目安は [ntt_scalar.md](ntt_scalar.md) にあります。

実装は [AVX2 の実装](ntt_avx2_impl.md) にあり、小道具は [ntt_avx2_tools.hpp](ntt_avx2_tools.md) が持ちます。
