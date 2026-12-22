---
title: 多素数の CRT の核
documentation_of: ../../neo/base/core/convolve/crt.hpp
---

任意の法 (素数でも合成数でもよい) の `ZMod<M>` の畳み込みを、いくつかの NTT の素数で求めて Garner の方法で戻す核です。本体は [crt_engine.hpp](crt_engine.md) の `CrtEngine<Kern>` にあり、このヘッダは既定の `Crt` を `CrtEngine<Ntt>` として置きます。スカラーの核で回すときは、crt.hpp の代わりに [crt_scalar.hpp](crt_scalar.md) を読みます。

```cpp
template <class Kern> struct CrtEngine {
 static constexpr int max_primes;
 static constexpr u32 prime(int t);
 static int count_for(int bound_len, int sz, int k, u32 M);
 template <u32 P> static void conv_at(const u32* a, int n, const u32* b, int m, int lo, int hi, u32* out);
 template <int CAP= max_primes, class F> static void each(int cnt, F&& f);
 static void garner(const u32* r, std::size_t stride, int cnt, int size, u32 M, u32* out);
 template <class K> static void convolve_range(const K* a, int n, const K* b, int m, int lo, int hi, K* out);
};
using Crt= CrtEngine<Ntt>;  // 既定の核 (AVX2)
```

- 素数は 2^20 以上 2^23 までの 2 冪を $P - 1$ が持つ、$2^{30}$ 未満の 12 本です。2 の指数の大きい順に並べるので、長さ `len` の畳み込みに使える素数は先頭からの本数になります。
- `count_for(bound_len, sz, k, M)` は、値の上界 `bound_len^(1+k) M^2` を覆うのに要る素数の本数を返します (覆えなければ 0)。$k = 0$ は普通の畳み込み (上界 $\min(n, m) M^2$)、$k = |S|$ は Hurwitz 級数環の積です。
- `each<CAP>(cnt, f)` は、先頭 `cnt` 本の素数それぞれで `f<T, P>()` を呼びます ($T$ は番号、$P$ は素数)。素数の数だけ核が実体になるので、本数の上限が分かっているときは `CAP` で絞ると、コンパイルが速くなります。
- `conv_at<P>(a, n, b, m, lo, hi, out)` は、素数 $P$ の下での積の `lo` 次から `hi - 1` 次までです。値は $2P$ 未満で受け取り、$2P$ 未満で書きます。どの素数も $2P > 2^{30}$ なので、$2^{30}$ 未満の値は剰余を取らずに渡せます。`a` と `b` が同じ列なら 2 乗として求めます。
- `garner(r, stride, cnt, size, M, out)` は、素数ごとの剰余の表から $x_k \bmod M$ を求めて `out[k]` に書きます。表は、素数 `prime(t)` の剰余が `r[t * stride + k]` にある並びです。$x_k$ は素数の積未満の一意な値で、書く値は $2M$ 未満です (`ZMod` の値の持ち方と同じです)。
- `convolve_range` は畳み込みの共通の口です。法が $2^{30}$ 未満なので、素数は 3 本までで足ります。短い側が 60 項未満の積と、変換の長さが $2^{23}$ を超える積は、素朴な積に回します。

`each` と `conv_at` と `garner` は、素数ごとの畳み込みの前後に掛け算を挟む道具 ([Hurwitz 級数環の積](../poly/hurwitz.md)) が使います。

この核を include すると、任意の `ZMod<M>` について既定の核になります。`ntt_friendly` な素数については、単独の NTT の核 (`ntt.hpp`) の宣言が優先されます。

```cpp
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/crt.hpp"
std::vector<ZMod<0>> c= convolve<Crt>(a, b);  // 法は ZMod<0>::set_mod で決めたもの
```

この核の `garner` は畳み込みの復元用で、合同式の組 $x \equiv r_i \pmod{m_i}$ を解く関数ではありません。法が互いに素でない組も解く関数は `neo/base/core/nt/chinese_remainder.hpp` にあります。

## 中身

剰余 $r_t$ から、混合基数の桁 $c_t = r_t W_t^{-1} - \sum_{s < t} c_s W_s W_t^{-1} \bmod q_t$ を求めます ($W_t = q_0 \cdots q_{t-1}$)。$x = \sum_t c_t W_t$ なので、これを法 $M$ で足し合わせます。掛ける相手はどれも定数なので、商を前もって求めておく Shoup の方法で掛け、64 bit の剰余の計算を使いません。

計算は 128 個ずつの塊で進めます。GCC の `-O2` は、長さが定数の繰り返しだけをベクトルの命令にするためです。桁のまま受け取りたい道具 ([多倍長整数の積](../nt/basic_bigint.md) と [mod 2^64 の核](mod2n.md)) は、同じ塊の計算を `crt_internal::mixed_radix` で呼びます。

## 核の選び方

このヘッダは、crt.hpp より先に [ntt_scalar.hpp](ntt_scalar.md) を読んでいると `ntt.hpp` を読まず、`Crt` が `CrtEngine<NttScalar>` になります。どちらの核も読んでいないか ntt.hpp を読んでいるときは、`Crt` は `CrtEngine<Ntt>` (AVX2) です。

Codeforces に貼るソースは [crt_scalar.hpp](crt_scalar.md) で作ります。大きさは [ntt.md](ntt.md) の「Codeforces の 64 KiB に収める」の表にあります。
