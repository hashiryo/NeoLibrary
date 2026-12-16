---
title: mod 2^64 の畳み込みの核 (スカラー)
documentation_of: ../../neo/base/core/convolve/mod2n_scalar.hpp
---

[mod2n.hpp](mod2n.md) と同じ口で、核を `NttScalar` にした既定の `Mod2N` を置きます。閉包が小さいので、Codeforces のソースの上限 64 KiB に収めたいときに mod2n.hpp の代わりに読みます。

```cpp
#include "neo/base/core/convolve/mod2n_scalar.hpp"
auto c= convolve<Mod2N>(a, b);  // vector<unsigned long long> どうしの積 mod 2^64
```

- 置く名前は mod2n.hpp と同じ `Mod2N` です。mod2n.hpp の代わりにこのヘッダを読むと、`Mod2N` の指す型だけが `Mod2NKernel<NttScalar>` に変わります。
- ntt.hpp は読みません。読むヘッダを全部展開し、展開したヘッダのコメントを落として連続する空行を詰めた 1 ファイルは 48,420 バイトで、64 KiB (65,536) に入ります。mod2n.hpp は既定の核 (AVX2) を読むので 85,679 バイトです。
- 同じスカラーの選択は、mod2n.hpp より先に [ntt_scalar.hpp](ntt_scalar.md) を読んでもできます。ただし提出用の展開は `#include` をプリプロセスの条件に関係なく展開するので、その形では使っていない枝の ntt.hpp も 1 ファイルに入り、94,033 バイトになります。Codeforces に貼るソースはこのヘッダで作ってください。
- `unsigned long long` は基本型なので既定の核にはなれません。使うときは `convolve<Mod2N>(a, b)` のように核を書きます ([mod2n.md](mod2n.md) の説明と同じです)。
