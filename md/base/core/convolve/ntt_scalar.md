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

口は `struct Ntt` ([ntt.hpp](ntt.md) の `Ntt`) と同じです。`NttSimd` ([ntt_simd.md](ntt_simd.md)) より遅いかわりに、閉包が小さく、Codeforces のソースの上限 64 KB に収まります。多素数の核や FPS の道具も、この核を名指しすればスカラーのまま閉じます。

```cpp
using CrtScalar= CrtEngine<NttScalar>;  // crt_engine.hpp と ntt_scalar.hpp を読む
auto g= fps::inv<NttScalar>(f, n);      // fps.hpp と ntt_scalar.hpp を読む
auto r= poly_roots(f);                  // ntt_scalar.hpp を読めば Kern の既定が NttScalar
```

閉包の大きさの目安です。読むヘッダを全部展開し、展開したヘッダのコメントを落として連続する空行を詰めた 1 ファイルのバイト数です。表の「読むヘッダ」は、その代表を作るときに include するヘッダです。

| 代表 | 読むヘッダ | バイト |
| --- | --- | ---: |
| 998244353 の畳み込み | `convolve.hpp`、`ntt_scalar.hpp` | 40,701 |
| 10^9+7 の畳み込み (Crt) | `crt_engine.hpp`、`ntt_scalar.hpp` | 46,964 |
| FPS の inv と exp | `fps.hpp`、`ntt_scalar.hpp` | 53,061 |
| poly_roots | `poly_roots.hpp`、`ntt_scalar.hpp` | 57,546 |

どれも 64 KiB (65,536) に入ります。

1 つの翻訳単位に include する核は 1 本だけです。AVX2 の核 ([ntt_simd.hpp](ntt_simd.md)) と一緒に include すると、[ntt_common.hpp](ntt_common.md) の印の検査でエラーになります。

実装は [スカラーの実装](ntt_scalar_impl.md) にあります。
