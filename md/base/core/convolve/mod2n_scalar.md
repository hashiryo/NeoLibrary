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
- ntt.hpp は読みません。1 ファイルに展開した大きさは [ntt.md](ntt.md) の「Codeforces の 64 KiB に収める」の表にあり、64 KiB に入ります。
- 同じスカラーの選択は、mod2n.hpp より先に [ntt_scalar.hpp](ntt_scalar.md) を読んでもできます。ただし、その書き方を [提出用に展開](ntt.md) すると、使わない AVX2 の核も 1 ファイルに入ります。Codeforces に貼るソースはこのヘッダで作ってください。
- `unsigned long long` は基本型なので既定の核にはなれません。使うときは `convolve<Mod2N>(a, b)` のように核を書きます ([mod2n.md](mod2n.md) の説明と同じです)。
