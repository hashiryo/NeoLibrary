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

## 中身

値の上界 $\min(n, m) (2^{64} - 1)^2 < \min(n, m) 2^{128}$ を覆う本数の NTT 素数 (`crt.hpp` の 2^30 前後の素数) で核を回し、Garner の方法で 2^64 に戻します。$\min(n, m) \le 2^{19}$ なら 5 本 (積は $2^{149}$ ほど) で覆えます。Garner の桁 $c_t$ は素数で決め、$x = \sum_t c_t W_t$ ($W_t = q_0 \cdots q_{t-1}$) の計算だけ 2^64 の剰余で行います。

$2^{64}$ は `ZMod` の上限 $2^{30}$ を超えるので、`Crt` (法が `ZMod` の値) の口では扱えません。値は `unsigned long long` のまま渡します。

変換の長さが 2^20 を超える形や、素数を足りるだけ取れない形は `Naive` に落ちます。

## 核の選び方と大きさ

このヘッダは、mod2n.hpp より先に [ntt_scalar.hpp](ntt_scalar.md) を読んでいると `ntt.hpp` を読まず、`Mod2N` が `Mod2NKernel<NttScalar>` になります。どちらの核も読んでいないか ntt.hpp を読んでいるときは、`Mod2N` は今までどおり `Mod2NKernel<Ntt>` (AVX2) です。

提出用の展開 ([ntt.md](ntt.md) の「Codeforces の 64 KiB に収める」の節) は `#include` をプリプロセスの条件に関係なく展開するので、ntt_scalar.hpp を先に読む形では使っていない枝の ntt.hpp も 1 ファイルに入ります。Codeforces に貼るソースは [mod2n_scalar.hpp](mod2n_scalar.md) で作ります。読むヘッダを全部展開し、展開したヘッダのコメントを落として連続する空行を詰めた 1 ファイルのバイト数です。

| 形 | 直す前 | 直した後 | 64 KiB |
| --- | ---: | ---: | --- |
| mod2n.hpp (既定の核) | 85,584 | 85,679 | 超える |
| ntt_scalar.hpp を先に読む形 | 93,938 (組めない) | 94,033 | 超える |
| mod2n_scalar.hpp | - | 48,420 | 入る |
