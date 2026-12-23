---
title: 合成の段の計算の AVX2 の実装
documentation_of: ../../neo/base/core/convolve/ntt_avx2_compose.hpp
---

[ntt_compose.hpp](ntt_compose.md) が読む、AVX2 の実装です。提出から直接 include するものではありません。

スカラーの核 ([ntt_scalar.hpp](ntt_scalar.md)) を先に読んだときは使わないので、提出用の展開から外せます ([ntt.md](ntt.md) の「Codeforces の 64 KiB に収める」)。

積の変換を、y の評価点ごとの区画に分けて扱います。核の変換は、途中の値にひねりを先に掛けておく作りなので、区画の中の計算は、どの区画でも同じです。区画の係数の前半だけを別の配列に詰めて持ち、y についての段は、その配列の上で回します。
