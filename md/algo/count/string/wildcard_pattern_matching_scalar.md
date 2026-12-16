---
title: ワイルドカード一致 (スカラー)
documentation_of: ../../neo/algo/count/string/wildcard_pattern_matching_scalar.hpp
---

[ワイルドカード一致](wildcard_pattern_matching.md) を、スカラーの核 ([ntt_scalar.hpp](../../../base/core/convolve/ntt_scalar.md)) だけで回す入口です。関数の名前と引数、返す値は wildcard_pattern_matching.hpp と同じで、中身は [本体](wildcard_pattern_matching_impl.md) を共有します。

```cpp
#include "neo/algo/count/string/wildcard_pattern_matching_scalar.hpp"
std::vector<char> r= wildcard_pattern_matching(s, t);
```

- 閉包が小さいので、Codeforces のソースの上限 64 KiB に収めたいときに wildcard_pattern_matching.hpp の代わりに読みます。読むヘッダを全部展開し、展開したヘッダのコメントを落として連続する空行を詰めた 1 ファイルは 41,781 バイトで、64 KiB (65,536) に入ります。wildcard_pattern_matching.hpp は既定の核 (AVX2) を読むので 79,004 バイトです。
- 同じスカラーの選択は、wildcard_pattern_matching.hpp より先に ntt_scalar.hpp を読んでもできます。ただし提出用の展開は `#include` をプリプロセスの条件に関係なく展開するので、その形では使っていない枝の ntt.hpp も 1 ファイルに入り、87,358 バイトになります。Codeforces に貼るソースはこのヘッダで作ってください。
