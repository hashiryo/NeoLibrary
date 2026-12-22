---
title: 多素数の CRT の核 (スカラー)
documentation_of: ../../neo/base/core/convolve/crt_scalar.hpp
---

[crt.hpp](crt.md) と同じ口で、核を `NttScalar` にした既定の `Crt` を置きます。閉包が小さいので、Codeforces のソースの上限 64 KiB に収めたいときに crt.hpp の代わりに読みます。

```cpp
#include "neo/base/core/convolve/crt_scalar.hpp"
std::vector<ZMod<1000000007>> c= convolve<Crt>(a, b);  // Crt は CrtEngine<NttScalar>
```

- 置く名前は crt.hpp と同じ `Crt` です。crt.hpp の代わりにこのヘッダを読むと、`Crt` の指す型だけが `CrtEngine<NttScalar>` に変わります。提出の `convolve<Crt>(a, b)` はそのままです。
- `default_kernel` と `default_crt_engine` も置くので、`convolve(a, b)` の既定や Hurwitz 級数環の道具からも見つかります。`ntt_friendly` な素数では、[ntt_scalar.hpp](ntt_scalar.md) の制約の付いた宣言が優先されます。
- ntt.hpp は読みません。1 ファイルに展開した大きさは [ntt.md](ntt.md) の「Codeforces の 64 KiB に収める」の表にあり、64 KiB に入ります。
- 同じスカラーの選択は、crt.hpp より先に [ntt_scalar.hpp](ntt_scalar.md) を読んでもできます。ただし、その書き方を [提出用に展開](ntt.md) すると、使わない AVX2 の核も 1 ファイルに入ります。Codeforces に貼るソースはこのヘッダで作ってください。
