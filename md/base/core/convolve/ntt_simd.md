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

`NttSimd` の関数は [ntt.md](ntt.md) にあります。既定の核の型として `ntt_internal::default_ntt<ZMod<P>>::type` が `NttSimd` になり、`default_kernel(const ZMod<P>*)` の宣言もこのヘッダが置きます。

1 つの翻訳単位に include する核は 1 本だけです。スカラーの核 ([ntt_scalar.hpp](ntt_scalar.md)) と一緒に include すると、[ntt_common.hpp](ntt_common.md) の印の検査でエラーになります。スカラーの核より速い代わりに、1 ファイルに展開した大きさは大きくなります。大きさの表は [ntt.md](ntt.md) の「Codeforces の 64 KiB に収める」の節にあります。

実装は [AVX2 の実装](ntt_avx2_impl.md) にあり、小道具は [ntt_avx2_tools.hpp](ntt_avx2_tools.md) が持ちます。
