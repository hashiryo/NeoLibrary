---
title: SIMD の入口
documentation_of: ../../neo/base/core/util/simd.hpp
---

AVX2 の intrinsics を使うヘッダの入口です。x86_64 なら `<immintrin.h>`、ほかは SIMDe の `<simde/x86/avx2.h>` を読みます。

```cpp
#ifdef __x86_64__
#include <immintrin.h>
#else
#include <simde/x86/avx2.h>
#endif
```

SIMDe を通すときは、組む側が `-DSIMDE_ENABLE_NATIVE_ALIASES` を定義します。このヘッダは入口だけで、AVX2 の判定の補助 (`chunks_*` など) は置いていません。
