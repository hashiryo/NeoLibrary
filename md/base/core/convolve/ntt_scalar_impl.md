---
title: NTT のスカラーの実装
documentation_of: ../../neo/base/core/convolve/ntt_scalar_impl.hpp
---

[単独の NTT の核](ntt.md) の実装の 1 つで、基数 4 のスカラー版です。`ntt.hpp` が、`__AVX2__` も `SIMDE_ENABLE_NATIVE_ALIASES` も無いときに読み込みます。`NEO_NTT_SCALAR` を定義したときもこちらが選ばれます。

提出から直接 include するものではありません。`ntt.hpp` を include すると、環境に応じてこの実装か [AVX2 の実装](ntt_avx2_impl.md) が選ばれ、`Ntt` と `ntt_internal` の名前が生えます。口は 2 つの実装で同じなので、使う側は切り替えを気にしません。

段のひねりは段ごとの表 (段の長さの 3/4 項) に持ち、内側の繰り返しでは掛け直しません。表は段ごとに詰め直し、その置き場と畳み込みの作業の配列は `thread_local` で残して、確保を繰り返しません。dft は DIF で、評価点は index の 4 進の桁を逆にした順に入ります。idft は DIT でその逆です。短い側が 60 未満の積や、変換の長さが法で割り切れない形は、この実装に来る前に `Naive` に回ります。

変換を作り置きする口 ([単独の NTT の核](ntt.md) の `forward` など) は、`dft` と `idft` をそのまま使います。変換の値は `ZMod` のまま持ち、積と和も `ZMod` のまま行うので、作り置きした側の変換を省いた分がそのまま速くなります。
