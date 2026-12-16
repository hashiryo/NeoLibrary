---
title: 単独の NTT の核
documentation_of: ../../neo/base/core/convolve/ntt.hpp
---

`ZMod<P>` (P は NTT に使える素数) の畳み込みを、基数 4 の NTT で求める核です。既定の核で、中身は 8 レーンの AVX2 の実装 `NttSimd` です。核は名前で選びます。

- 既定の `ntt.hpp` は [ntt_simd.hpp](ntt_simd.md) を読んで `using Ntt= NttSimd;` を置きます。分岐は書いていません。x86 は `<immintrin.h>`、ほかは SIMDe で同じ道を通ります。
- スカラーの核は [ntt_scalar.hpp](ntt_scalar.md) の `NttScalar` です。速さは落ちますが閉包が小さく、Codeforces のソースの上限 64 KiB に収めたいときはこちらを名指しします。
- 1 つの翻訳単位に include する核は 1 本だけです。2 本目を include するとエラーになります。核どうしを比べるときは提出を分けます。
- `NEO_NTT_SCALAR` は無くなりました。核はマクロではなく、include するヘッダと型の名前で選びます。

どちらの核も口と評価点の並びは同じです。

```cpp
struct NttSimd {  // NttScalar も同じ口
 template <class K> static void convolve_range(const K* a, int n, const K* b, int m, int lo, int hi, K* out);
 template <unsigned P> requires ntt_friendly<P> static void dft(ZMod<P>* a, int n);
 template <unsigned P> requires ntt_friendly<P> static void idft(ZMod<P>* a, int n);
 template <unsigned P> requires ntt_friendly<P> static void dft_doubling(ZMod<P>* a, int n);
 template <unsigned P> requires ntt_friendly<P> static void even_dft(ZMod<P>* a, int n);
 template <unsigned P> requires ntt_friendly<P> static void odd_dft(ZMod<P>* a, int n);
 // 変換を作り置きして使い回す口 (下の「変換の作り置き」)
 template <class K> using Transform= ntt_internal::NttTransform<K>;
 template <unsigned P> requires ntt_friendly<P> static void forward(const ZMod<P>* a, int n, int l, ntt_internal::NttTransform<ZMod<P>>& t);
 template <unsigned P> requires ntt_friendly<P> static void pointwise_mul(ntt_internal::NttTransform<ZMod<P>>& dst, const ntt_internal::NttTransform<ZMod<P>>& a, const ntt_internal::NttTransform<ZMod<P>>& b);
 template <unsigned P> requires ntt_friendly<P> static void pointwise_mul_add(ntt_internal::NttTransform<ZMod<P>>& dst, const ntt_internal::NttTransform<ZMod<P>>& a, const ntt_internal::NttTransform<ZMod<P>>& b);
 template <unsigned P> requires ntt_friendly<P> static void pointwise_add(ntt_internal::NttTransform<ZMod<P>>& dst, const ntt_internal::NttTransform<ZMod<P>>& a);
 template <unsigned P> requires ntt_friendly<P> static void inverse(const ntt_internal::NttTransform<ZMod<P>>& t, ZMod<P>* out);
};
using Ntt= NttSimd;
```

`convolve_range` は畳み込みの共通の口 (`convolve.hpp`) から呼ばれる形です。`out[k - lo] = Σ_{i+j=k} a[i] b[j]` を書き、`a` と `b` が同じ配列なら 2 乗として求めます。巡回の長さは `max(hi, n + m - 1 - lo)` 以上の 2 冪です。作業用の配列は長さごとに残すので、小さい畳み込みを何度も呼ぶ道具 (relaxed など) でも確保の費用がかかりません。

- `dft` は DIF で、bit 反転の並べ替えをせず、index の 4 進の桁を逆にした順に評価値を置きます (2 の指数が奇数のときは最後に基数 2 の段を 1 つ)。`idft` は DIT でその逆です。入出力はどちらもふつうの表現 (ZMod の値) です。
- `dft_doubling` は、長さ $n$ の変換から長さ $2n$ の変換を作ります (係数に戻して 0 を詰めて変換する素直な形)。
- `even_dft` と `odd_dft` は、長さ $n$ の変換から、偶数次の部分と奇数次の部分の長さ $n/2$ の変換を作ります。
- AVX2 の核は値とひねりを Montgomery の表現で持って段を回し、段の入出力で直します。段のひねりの表は長さごとに 1 回だけ作って残します。

## 変換の作り置き

同じ列を何度も掛けるとき (多倍長整数の割り算の塊ごとの積、relaxed の畳み込み) は、変換を 1 回だけ作って使い回せます。`NttTransform<K>` は長さ `l` の変換を核の内部の表現のまま持つ型で、中身は外から読みません。

```cpp
Ntt::Transform<Z> tb, ta, t;
Ntt::forward(b.data(), m, l, tb);  // b の変換を 1 回だけ作る (m <= l)
Ntt::forward(a.data(), n, l, ta);  // a の変換 (呼ぶたびに作り直す)
Ntt::pointwise_mul(t, ta, tb);     // t = ta * tb (評価点ごとの積)
Ntt::inverse(t, out);              // out[0..l) に巡回畳み込み
```

- `forward(a, n, l, t)` は `a[0..n)` を 0 で `l` まで埋めて長さ `l` の変換にします。`1 <= n <= l`、`l` は 2 の冪で 128 以上、`P - 1` を割ることです。作業の配列は `t` の中に残すので、同じ長さなら確保しません。
- `pointwise_mul(dst, a, b)` は `dst = a * b`、`pointwise_mul_add` は `dst += a * b`、`pointwise_add` は `dst += a` です。長さの等しい変換どうしだけを混ぜられ、`dst` は `a` や `b` と同じものでもかまいません。
- `inverse(t, out)` は変換を係数に戻して `out[0..l)` に書きます。`out` は `t` と重ならないようにします。
- 約束は、`inverse(pointwise_mul(forward(a), forward(b)))` が長さ `l` の巡回畳み込みになることです (`l >= n + m - 1` なら線形の畳み込みと一致します)。積の和を 1 回の逆変換にまとめてもかまいません。`inverse(forward(a))` は `a` に戻ります。
- 核が変換の口を持つかは、`Ntt::Transform<K>` と上の呼び出しがあるかで見分けられます (relaxed はそうしています)。`Naive` などは持ちません。

AVX2 の核は `rec` の段の列を順変換・葉の積・逆変換の 3 つに分けた形で、葉の積の `R^{-1}` を `R` で消して「積の変換」にそろえます。スカラーの核は `dft` と `idft` をそのまま使い、値は `ZMod` のまま持ちます。

`ntt_friendly<P>` は、$P > 2$ が素数で、$P - 1$ が $2^{20}$ で割り切れることです (2^20 までの変換を約束します)。`ntt_friendly` でない素数、実行時の法 `ZMod<0>`、`ZMod` 以外の係数は、素朴な積 (`Naive`) に回します。

## Codeforces の 64 KiB に収める

Codeforces のソースの上限は 64 KiB です。既定の `ntt.hpp` (AVX2) は、代表の閉包がどれも上限を超えます。上限に収めたいときは [ntt_scalar.hpp](ntt_scalar.md) を読んで `NttScalar` を名指しします。読むヘッダを全部展開し、展開したヘッダのコメントを落として連続する空行を詰めた 1 ファイルのバイト数です。代表の読むヘッダは [ntt_scalar.md](ntt_scalar.md) の表と同じで、核のヘッダだけを、スカラーの列は `ntt_scalar.hpp`、既定の列は `ntt.hpp` に替えています。

| 代表 | 既定 (AVX2) | スカラー |
| --- | ---: | ---: |
| 998244353 の畳み込み | 77,871 | 40,701 |
| 10^9+7 の畳み込み (Crt) | 84,134 | 46,964 |
| FPS の inv と exp | 90,231 | 53,061 |
| poly_roots | 94,716 | 57,546 |
| 核のヘッダだけ (`ntt.hpp` / `ntt_scalar.hpp`) | 75,710 | 38,540 |

スカラーの列は 64 KiB (65,536) に収まります。AVX2 を名指しした 998244353 の畳み込みは 77,871 で、上限を超えます。多倍長整数 (`BigInt.hpp`) は、スカラーの核にしても 64 KiB に入りません (下の表)。

### 核を選べるようになった 6 本

次の 6 本は、ntt.hpp を直に読んでいたため `NttScalar` を選べませんでした。今は ntt_scalar.hpp を先に読むと ntt.hpp を読まず、スカラーの核で回ります。

- crt.hpp、mod2n.hpp、wildcard_pattern_matching.hpp には、提出用の展開を小さくするためのスカラーの入口もあります。提出用の展開は `#include` をプリプロセスの条件に関係なく展開するので、ntt_scalar.hpp を先に読む形では使っていない枝の ntt.hpp も 1 ファイルに入るためです。Codeforces に貼るソースはその入口で作ります。
- BigInt.hpp、BinaryBigInt.hpp、multivariate.hpp は、スカラーの核にしても 64 KiB に入りません。本体と共通部 (is_prime、naive、mmap_alloc) が大きいためです。

| ヘッダ | スカラーの入口 | バイト | 64 KiB |
| --- | --- | ---: | --- |
| crt.hpp | crt_scalar.hpp | 47,116 | 入る |
| mod2n.hpp | mod2n_scalar.hpp | 48,420 | 入る |
| wildcard_pattern_matching.hpp | wildcard_pattern_matching_scalar.hpp | 41,781 | 入る |
| BigInt.hpp | ntt_scalar.hpp を先に読む | 66,543 (見積もり) | 超える |
| BinaryBigInt.hpp | ntt_scalar.hpp を先に読む | 69,363 (見積もり) | 超える |
| multivariate.hpp | ntt_scalar.hpp を先に読む | 68,467 (見積もり) | 超える |

見積もりは、使っていない枝の ntt.hpp の本文を除いたバイト数です。ntt_scalar.hpp を先に読む形の展開は、使っていない枝の本文も数えます。そのバイト数は次のとおりです。

- crt.hpp: 92,727
- mod2n.hpp: 94,033
- wildcard_pattern_matching.hpp: 87,358
- BigInt.hpp: 112,154
- BinaryBigInt.hpp: 114,974
- multivariate.hpp: 73,962

## 既定の核

`ntt.hpp` を include すると、`ntt_friendly` な素数について既定の核になります。多素数の CRT の核 ([crt.hpp](crt.md)) と一緒に include したときは、`ntt_friendly` な素数では制約の付いた宣言が優先されて、こちらが既定になります。
