---
title: 合成の段の計算の AVX2 の実装
documentation_of: ../../neo/base/core/convolve/ntt_avx2_compose.hpp
---

[ntt_compose.hpp](ntt_compose.md) が読む、AVX2 の実装です。提出から直接 include するものではありません。

スカラーの核 ([ntt_scalar.hpp](ntt_scalar.md)) を先に読んだときは使わないので、提出用の展開から外せます ([ntt.md](ntt.md) の「Codeforces の 64 KiB に収める」)。

長さの違う変換と逆変換を、1 つの再帰で同時に回します。長さ $l$ の列の節が、長さ $l / 2$ の列の半分の大きさの節に対応するので、区画の葉に着いたら、そこで積を取ってすぐに戻せます。
