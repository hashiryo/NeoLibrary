---
title: 列の要素ごとの計算の AVX2 の実装
documentation_of: ../../neo/base/core/convolve/ntt_avx2_elementwise.hpp
---

[elementwise.hpp](../poly/elementwise.md) が読む、AVX2 の実装です。提出から直接 include するものではありません。

スカラーの核 ([ntt_scalar.hpp](ntt_scalar.md)) を先に読んだときは使わないので、提出用の展開から外せます ([ntt.md](ntt.md) の「Codeforces の 64 KiB に収める」)。
