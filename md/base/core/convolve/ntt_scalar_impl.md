---
title: NTT のスカラーの実装
documentation_of: ../../neo/base/core/convolve/ntt_scalar_impl.hpp
---

[NTT の核 (スカラー)](ntt_scalar.md) の実装で、基数 4 のスカラー版です。核のヘッダ ([ntt_scalar.hpp](ntt_scalar.md)) が読み込みます。

提出から直接 include するものではありません。`ntt_scalar.hpp` を include すると、この実装と `NttScalar` の名前が生えます。[AVX2 の実装](ntt_avx2_impl.md) とは 1 つの翻訳単位に同居できないので、2 本目の核を include するとエラーになります。

段のひねりは段ごとの表 (段の長さの 3/4 項) に持ち、内側の繰り返しでは掛け直しません。表は段ごとに詰め直し、その置き場と畳み込みの作業の配列は `thread_local` で残して、確保を繰り返しません。dft は DIF で、評価点は index の 4 進の桁を逆にした順に入ります。idft は DIT でその逆です。短い側が 60 未満の積や、変換の長さが法で割り切れない形は、この実装に来る前に `Naive` に回ります。

変換を作り置きする口 ([単独の NTT の核](ntt.md) の `forward` など) は、`dft` と `idft` をそのまま使います。変換の値は `ZMod` のまま持ち、積と和も `ZMod` のまま行うので、作り置きした側の変換を省いた分がそのまま速くなります。
