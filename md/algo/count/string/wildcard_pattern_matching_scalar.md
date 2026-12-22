---
title: ワイルドカード一致 (スカラー)
documentation_of: ../../neo/algo/count/string/wildcard_pattern_matching_scalar.hpp
---

[ワイルドカード一致](wildcard_pattern_matching.md) を、スカラーの核 ([ntt_scalar.hpp](../../../base/core/convolve/ntt_scalar.md)) だけで回す入口です。関数の名前と引数、返す値は wildcard_pattern_matching.hpp と同じで、中身は [本体](wildcard_pattern_matching_impl.md) を共有します。

```cpp
#include "neo/algo/count/string/wildcard_pattern_matching_scalar.hpp"
std::vector<char> r= wildcard_pattern_matching(s, t);
```

- 閉包が小さいので、Codeforces のソースの上限 64 KiB に収めたいときに wildcard_pattern_matching.hpp の代わりに読みます。1 ファイルに展開した大きさは [ntt.md](../../../base/core/convolve/ntt.md) の「Codeforces の 64 KiB に収める」の表にあります。
- 同じスカラーの選択は、wildcard_pattern_matching.hpp より先に ntt_scalar.hpp を読んでもできます。ただし、その書き方を提出用に展開すると、使わない AVX2 の核も 1 ファイルに入ります。Codeforces に貼るソースはこのヘッダで作ってください。
