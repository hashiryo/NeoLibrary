---
title: NTT のスカラーの実装
documentation_of: ../../neo/base/core/convolve/ntt_scalar_impl.hpp
---

[NTT の核 (スカラー)](ntt_scalar.md) の実装で、基数 4 のスカラー版です。核のヘッダ ([ntt_scalar.hpp](ntt_scalar.md)) が読み込みます。

提出から直接 include するものではありません。`ntt_scalar.hpp` を include すると、この実装を使う `NttScalar` が定義されます。[AVX2 の実装](ntt_avx2_impl.md) とは 1 つの翻訳単位に同居できないので、2 本目の核を include するとエラーになります。

変換はいつも 1 点ごとの値まで下ろすので、`forward` と `dft` は同じ計算です。$1/l$ は積の結果に掛けておくので、`inverse` では掛けません (`idft` は最後に掛けます)。順変換は DIF、逆変換は DIT で、評価点は番号の 2 進の桁を逆にした順に入ります。基数 4 の段は中の 2 つの出力を入れ替えて書き、並べ替えの段は置きません。`times` と `product` は、`forward`、`mul`、`inverse` を順に呼びます。

段のひねりの表は長さごとに 1 回だけ作り、呼び出しの間で残します。表の大きさは段の長さの 3/4 で、全部の段を合わせても変換の長さと同じくらいです。畳み込みの作業の配列も残し、小さい畳み込みを何度も呼ぶ道具で確保を繰り返しません。
