---
title: NTT の核 (スカラー)
documentation_of: ../../neo/base/core/convolve/ntt_scalar.hpp
---

単独の NTT の核の 1 つで、基数 4 のスカラー版です。ベクトルを使わないので、どの処理系でも同じソースがそのまま通ります。このヘッダを include すると、その翻訳単位の既定の核になります。

```cpp
#include "neo/base/core/convolve/ntt_scalar.hpp"
#include "neo/base/core/convolve/convolve.hpp"
std::vector<ZMod<998244353>> c= convolve(a, b);            // NttScalar が既定になる
std::vector<ZMod<998244353>> d= convolve<NttScalar>(a, b);
```

口は `struct Ntt` ([ntt.hpp](ntt.md) の `Ntt`) と同じです。`NttSimd` ([ntt_simd.md](ntt_simd.md)) より遅いかわりに、閉包が小さく、Codeforces のソースの上限 64 KiB に収まります。多素数の核や FPS の道具も、この核を名指しすればスカラーのまま閉じます。

```cpp
using CrtScalar= CrtEngine<NttScalar>;  // crt_engine.hpp と ntt_scalar.hpp を読む
auto g= fps::inv<NttScalar>(f, n);      // fps.hpp と ntt_scalar.hpp を読む
auto r= poly_roots(f);                  // ntt_scalar.hpp を読めば Kern の既定が NttScalar
```

1 ファイルに展開した大きさと、道具ごとの核の選び方は、[ntt.md](ntt.md) の「Codeforces の 64 KiB に収める」の節にあります。

1 つの翻訳単位に include する核は 1 本だけです。AVX2 の核 ([ntt_simd.hpp](ntt_simd.md)) と一緒に include すると、[ntt_common.hpp](ntt_common.md) の印の検査でエラーになります。

実装は [スカラーの実装](ntt_scalar_impl.md) にあります。
