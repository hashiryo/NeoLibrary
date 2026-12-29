---
title: mod 2^64 の畳み込みの核
documentation_of: ../../neo/base/core/convolve/mod2n.hpp
---

`unsigned long long` の列どうしの積を、2^64 のラップアラウンドで求めます。本体は [mod2n_kernel.hpp](mod2n_kernel.md) の `Mod2NKernel<Kern>` にあり、このヘッダは既定の `Mod2N` を `Mod2NKernel<Ntt>` として置きます。スカラーの核で回すときは、mod2n.hpp の代わりに [mod2n_scalar.hpp](mod2n_scalar.md) を読みます。

```cpp
template <class Kern> struct Mod2NKernel { static void convolve_range(const unsigned long long* a, int n, const unsigned long long* b, int m, int lo, int hi, unsigned long long* out); };
using Mod2N= Mod2NKernel<Ntt>;
auto c = convolve<Mod2N>(a, b);  // vector<unsigned long long>
```

$c_k = \sum_{i+j=k} a_i b_j \bmod 2^{64}$ です。ほかの核と同じく、`convolve_range<Mod2N>` で積の一部の範囲だけも求められます。

`unsigned long long` は基本型なので既定の核にはできません (`default_kernel` を引数の型から ADL で見つけられないため)。使うときは `convolve<Mod2N>(a, b)` のように核を書きます。

負の値を含む `long long` の列は、`unsigned long long` に直して掛け、結果を `long long` に直します。真の係数が `long long` に収まれば、そのまま正しい値です (AtCoder Library の `convolution_ll` に当たります)。

## 中身

値の上界 $\min(n, m) (2^{64} - 1)^2 < \min(n, m) 2^{128}$ を覆う本数の NTT 素数 ([crt.hpp](crt.md) と同じ $2^{30}$ 前後の素数) で畳み込み、Garner の方法で $2^{64}$ に戻します。必要なのは 5 本までです (積は $2^{149}$ ほど)。

- 素数ごとの剰余は、値を $h 2^{32} + l$ と分けて $h (2^{32} \bmod q) + l$ で求めます。
- 素数ごとの積から混合基数の桁 $c_t$ を決め、$x = \sum_t c_t W_t$ ($W_t = q_0 \cdots q_{t-1}$) を $2^{64}$ の剰余で計算します。桁を求める計算は [crt.hpp](crt.md) と同じものです。

$2^{64}$ は `ZMod` の上限 $2^{30}$ を超えるので、`Crt` (法が `ZMod` の値) の口では扱えません。値は `unsigned long long` のまま渡します。

変換の長さは $2^{22}$ までです。それより長い積は、使える素数が足りないので `Naive` に回します。

## 核の選び方

このヘッダは、mod2n.hpp より先に [ntt_scalar.hpp](ntt_scalar.md) を読んでいると `ntt.hpp` を読まず、`Mod2N` が `Mod2NKernel<NttScalar>` になります。どちらの核も読んでいないか ntt.hpp を読んでいるときは、`Mod2N` は `Mod2NKernel<Ntt>` (AVX2) です。

Codeforces に貼るソースは [mod2n_scalar.hpp](mod2n_scalar.md) で作ります。大きさは [ntt.md](ntt.md) の「Codeforces の 64 KiB に収める」の表にあります。
