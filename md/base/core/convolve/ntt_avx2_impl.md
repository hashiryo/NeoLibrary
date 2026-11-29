---
title: NTT の AVX2 の実装
documentation_of: ../../neo/base/core/convolve/ntt_avx2_impl.hpp
---

[単独の NTT の核](ntt.md) の実装の 1 つです。`ntt.hpp` が、`__AVX2__` か `SIMDE_ENABLE_NATIVE_ALIASES` のときに読み込みます。x86 では intrinsics、ほかの処理系では SIMDe を通して、同じソースが動きます。

提出から直接 include するものではありません。`ntt.hpp` を include すると、環境に応じてこの実装か [スカラーの実装](ntt_scalar_impl.md) が選ばれ、`Ntt` と `ntt_internal` の名前が生えます。口は 2 つの実装で同じなので、使う側は切り替えを気にしません。`NEO_NTT_SCALAR` を定義すると、速さを比べるときにスカラーの実装を選べます。

値は Montgomery の表現 ($R = 2^{32}$) で持ち、変換の入口で直して出口で戻します。8 レーンで基数 4 の段を回し、段のひねりは全レーン同じ値にして表を小さくしています。小さい段はタイルに載せたまま回し、葉に当たる 8 次の積もまとめて取ります。短い側が 60 未満の積や、変換の長さが法で割り切れない形は、この実装に来る前に `Naive` に回ります。

この実装の元になった核 (procon-judge で書き比べたもの) では、self-ntt-convolution の合計が Xeon 6975P-C の x64-gcc で 130.9 ms でした。同じ回のスカラー基数 4 の実装が 199.4 ms、AVX2 の asm の核が 160.0 ms です。2^20 どうしの大きい形では asm に 1.6 倍負けます。
