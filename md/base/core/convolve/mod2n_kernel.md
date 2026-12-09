---
title: mod 2^64 の畳み込みの核の本体
documentation_of: ../../neo/base/core/convolve/mod2n_kernel.hpp
---

[mod 2^64 の畳み込みの核](mod2n.md) の本体で、核をテンプレート引数 `Kern` で受けます。既定の `Mod2N` は [mod2n.hpp](mod2n.md) が `Mod2NKernel<Ntt>` として置きます。

```cpp
template <class Kern> struct Mod2NKernel {
 static void convolve_range(const unsigned long long* a, int n, const unsigned long long* b, int m, int lo, int hi, unsigned long long* out);
};
auto c= convolve<Mod2NKernel<NttScalar>>(a, b);  // スカラーの核で 2^64 の積
```

`Kern` は [単独の NTT の核](ntt.md) の口 (`convolve_range`) を持つ型です。このヘッダは核を読まないので、使う側が核を include します。

素数の選び方と Garner の計算は [mod2n.md](mod2n.md) にあります。
