---
title: ワイルドカード一致の本体
documentation_of: ../../neo/algo/count/string/wildcard_pattern_matching_impl.hpp
---

[ワイルドカード一致](wildcard_pattern_matching.md) の関数の本体です。既定の核 (AVX2 の [ntt.hpp](../../../base/core/convolve/ntt.md)) を読む [wildcard_pattern_matching.hpp](wildcard_pattern_matching.md) と、スカラーの核 ([ntt_scalar.hpp](../../../base/core/convolve/ntt_scalar.md)) を読む [wildcard_pattern_matching_scalar.hpp](wildcard_pattern_matching_scalar.md) の両方から読みます。

関数の名前と引数、返す値は 2 つの入口で同じです。読み込む核のほかに、絞り込みのビットの計算が変わります。[simd.hpp](../../../base/core/util/simd.md) を先に読んでいれば AVX2 の命令で、いなければ 64 bit の整数で回します。

- 核のヘッダを先に読んでいないときは、何も置きません (`NEO_NTT_KERNEL` が `NEO_NTT_KERNEL_NONE` のとき)。これは、このヘッダを単独で組めるようにするためです。関数を使うときは、上の 2 つの入口のどちらかを読みます。
- このヘッダ自身は核を読みません。畳み込みは、入口が読んだ核の既定 (`default_kernel`) で回ります。
