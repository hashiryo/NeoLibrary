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
- ntt.hpp は読みません。読むヘッダを全部展開し、展開したヘッダのコメントを落として連続する空行を詰めた 1 ファイルは 47,116 バイトで、64 KiB (65,536) に入ります。crt.hpp は既定の核 (AVX2) を読むので 84,373 バイトです。
- 同じスカラーの選択は、crt.hpp より先に [ntt_scalar.hpp](ntt_scalar.md) を読んでもできます。ただし提出用の展開は `#include` をプリプロセスの条件に関係なく展開するので、その形では使っていない枝の ntt.hpp も 1 ファイルに入り、92,727 バイトになります。Codeforces に貼るソースはこのヘッダで作ってください。
