---
title: NTT の AVX2 の実装
documentation_of: ../../neo/base/core/convolve/ntt_avx2_impl.hpp
---

[NTT の核 (AVX2)](ntt_simd.md) の実装です。核のヘッダ ([ntt_simd.hpp](ntt_simd.md)) が読み込みます。x86 では intrinsics、ほかの処理系では SIMDe を通して、同じソースが動きます。

提出から直接 include するものではありません。`ntt_simd.hpp` を include すると、この実装と `NttSimd` の名前が生えます。[スカラーの実装](ntt_scalar_impl.md) とは 1 つの翻訳単位に同居できないので、2 本目の核を include するとエラーになります。

値は Montgomery の表現 ($R = 2^{32}$) で持ち、変換の入口で直して出口で戻します。8 レーンで基数 4 の段を回し、段のひねりは全レーン同じ値にして表を小さくしています。小さい段はタイルに載せたまま回し、葉に当たる 8 次の積もまとめて取ります。短い側が 60 未満の積や、変換の長さが法で割り切れない形は、この実装に来る前に `Naive` に回ります。

変換を作り置きする口 ([単独の NTT の核](ntt.md) の `forward` など) は、畳み込みの `rec` が 2 つの列の順変換・葉の積・逆変換を 1 回で回すのを、3 つに分けた形です。`fwd_full` が順変換、`leaf_mul` などが葉の積、`inv_full` が逆変換です。値はふつうの表現のまま持ち、段のひねりは Shoup の方法で掛けます。葉の積は Montgomery の MAC なので $R^{-1}$ が 1 回付き、これを $R$ で消して「積の変換」にそろえ、逆変換の最後に $1/m$ ($l = 8m$) を掛けて係数に戻します。段の列は `rec` と同じなので、2 つの変換を作って掛けて逆変換する形は `convolve_range` とほぼ同じ速さで、作り置きした側の変換を省いた分だけ速くなります (手元の Apple M2 Max の SIMDe で、2 つの変換を作る形が `convolve_range` の 1.02〜1.06 倍、片方を省く形が 0.73〜0.81 倍)。

この実装の元になった核 (procon-judge で書き比べたもの) では、self-ntt-convolution の合計が Xeon 6975P-C の x64-gcc で 130.9 ms でした。同じ回のスカラー基数 4 の実装が 199.4 ms、AVX2 の asm の核が 160.0 ms です。2^20 どうしの大きい形では asm に 1.6 倍負けます。
