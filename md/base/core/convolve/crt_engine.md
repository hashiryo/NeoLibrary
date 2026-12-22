---
title: 多素数の CRT の核の本体
documentation_of: ../../neo/base/core/convolve/crt_engine.hpp
---

[多素数の CRT の核](crt.md) の本体で、核をテンプレート引数 `Kern` で受けます。既定の `Crt` は [crt.hpp](crt.md) が `CrtEngine<Ntt>` として置きます。

```cpp
template <class Kern> struct CrtEngine {
 static constexpr int max_primes;
 static constexpr u32 prime(int t);
 static int count_for(int bound_len, int sz, int k, u32 M);
 template <u32 P> static void conv_at(const u32* a, int n, const u32* b, int m, int lo, int hi, u32* out);
 template <int CAP= max_primes, class F> static void each(int cnt, F&& f);
 static void garner(const u32* r, std::size_t stride, int cnt, int size, u32 M, u32* out);
 template <class K> static void convolve_range(const K* a, int n, const K* b, int m, int lo, int hi, K* out);
};
```

`Kern` は [単独の NTT の核](ntt.md) の口 (`convolve_range`) を持つ型です。このヘッダは核を読まないので、使う側が核を include します。

```cpp
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/crt_engine.hpp"
#include "neo/base/core/convolve/ntt_scalar.hpp"
using CrtScalar= CrtEngine<NttScalar>;
auto c= convolve<CrtScalar>(a, b);  // スカラーの核で法 10^9+7 の畳み込み
```

素数の選び方、それぞれの口の約束、Garner の計算は [crt.md](crt.md) にあります。
