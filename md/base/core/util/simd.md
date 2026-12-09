---
title: SIMD の入口
documentation_of: ../../neo/base/core/util/simd.hpp
---

AVX2 の intrinsics を使うヘッダの入口です。x86_64 なら `<immintrin.h>`、ほかは SIMDe の `<simde/x86/avx2.h>`、`<simde/x86/fma.h>`、`<simde/x86/clmul.h>` を読みます。

```cpp
#ifdef __x86_64__
#include <immintrin.h>
#else
#include <simde/x86/avx2.h>
#include <simde/x86/fma.h>
#include <simde/x86/clmul.h>
#endif
#define NEO_SIMD 1
```

SIMD を使うヘッダは、`#if defined(NEO_SIMD)` で囲みます。`__AVX2__`、`__BMI2__`、`__FMA__`、`__PCLMUL__` のような機能マクロでは分けません。機能マクロは `#pragma GCC target` のあとでも立たないことがあり (GCC 13 以前の C++)、経路が処理系とビルドの仕方で変わってしまうためです。`NEO_SIMD` は x86 でも SIMDe の道でも必ず立つので、同じソースが同じ道を通ります。

`fma` と `clmul` をここで読むのは、`mertens.hpp` と `GF2p64.hpp` がそれぞれ手で読んでいたものを畳んだためです。BMI2 の `pdep` と `pext` はここでは足しません。SIMDe 0.8.4 の `bmi.h` にも `pdep` と `pext` はありますが、ループで書かれていて速くないので、x86 は intrinsic、ほかは手書きの代わりを使います。

SIMDe を通すときは、組む側が `-DSIMDE_ENABLE_NATIVE_ALIASES` を定義します。このヘッダは入口だけで、AVX2 の判定の補助 (`chunks_*` など) は置いていません。
