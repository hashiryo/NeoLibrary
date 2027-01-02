---
title: 多項式の根
documentation_of: ../../neo/algo/compute/poly/poly_roots.hpp
---

素数 $p$ を法とする多項式の根を、重複なしで求めます。

```cpp
template <class Z, class Kern= typename ntt_internal::default_ntt<Z>::type> std::vector<Z> poly_roots(std::vector<Z> f);
```

`Z` は `ZMod` で、法は素数であることが要ります。根の順は決めていません。$f$ が 0 か定数なら、空を返します。

`Kern` は NTT の核で、既定はその翻訳単位で include した核です (`ntt.hpp` を読めば `NttSimd`、`ntt_scalar.hpp` を読めば `NttScalar`)。このヘッダは核を読まないので、使う側が核を include します ([fps](../../../base/core/poly/fps.md) と同じ形です)。

```cpp
#include "neo/base/core/convolve/ntt.hpp"   // または ntt_scalar.hpp
#include "neo/algo/compute/poly/poly_roots.hpp"
auto r= poly_roots(f);  // include した核が既定になる
```

核を名指しするときは `poly_roots<Z, NttScalar>(f)` のように書きます。

法 $p$ の $p - 1$ の 2 の冪が足りるときは、tangent Graeffe 変換で根を求める道を通します。それ以外の法 ($10^9 + 7$ など $p - 1$ の 2 の冪が小さいもの、実行時の法 `ZMod<0>`、法 2) では、Cantor–Zassenhaus の方法に落ち、FFT を使いません。

## 中身

### tangent Graeffe (2 の冪が足りる法)

Grenet、van der Hoeven、Lecerf の方法です ("Randomized root finding over finite FFT-fields using tangent Graeffe transforms"、ISSAC 2015)。

乱択の $t$ で $g = f(x + t)$ を作り ($g(0) \ne 0$)、$g$ と $g'$ に Graeffe 変換を $k$ 段かけます。$g$ の根 $r$ は $r^{2^k}$ に移るので、$F_p$ の根は $(p - 1)/2^k$ 次の部分群 $H$ に落ちます。$H$ の上で $A_k$、$x A_k'(x)$、$B$ ($A_k$ の tangent の部分) を評価し、単根の零点 $z$ からは根 $z A_k'(z) / B(z)$ を戻します。

$f$ の重根と、2 乗で同じ点に落ちた根は $A_k$ の重なった零点になるので、途中の段の多項式の零点を coset の上で 8 段ずつたどって拾います。coset の零点が 1 つだけなら、その点は重根の像 (多重度は段で変わらない) なので、$B$ を評価せずに次の段へ送ります。段 0 では $g$ の零点がそのまま根です。

Graeffe の 1 段は $A_{j+1}(x^2) = A_j(x) A_j(-x)$、$B_{j+1}(x^2) = (A_j(x) B_j(-x) + B_j(x) A_j(-x)) / 2$ です。後者は $A_j(x) B_j(-x)$ の偶数次の項なので、$A_j$ と $B_j$ を長さ $2N$ 以上の変換にし、`graeffe` で偶数次の項を長さ半分の変換のまま取ります ([ntt_graeffe.md](../../../base/core/convolve/ntt_graeffe.md))。次の段の長さ $2N$ の変換は、前半がその結果と同じなので、後ろ半分だけを作ります ([ntt_double.md](../../../base/core/convolve/ntt_double.md) の `doubling`)。1 段の変換は、長さ半分の逆変換 2 本と順変換 2 本です。$B$ は 1 段ごとに 2 で割るので、根は $z A'(z) / B(z)$ で戻ります。係数は、あとで零点をたどる段のものだけを残します。

$H$ の評価は、$p - 1$ の奇数部分 $\mathrm{odd}$ 個の coset の上で、長さ $n = 2^l$ ($l = m - k$) の変換で行います。coset $vW$ ($W$ は 1 の $n$ 乗根の全体) ごとに、多項式を $x^n - v^n$ で割った余りに畳み、$v^r$ を掛けてから変換します。

- AVX2 の核では、8 つの coset を 8 レーンに並べて同時に回します。8 本の列をレーンに並べると、核の `forward` (葉で止める変換) が列ごとの長さ $n$ の DFT になります。畳む所は、$v^n$ の冪との内積として、剰余を取らずに 64 bit に貯めます。内積は 4 つずつまとめて取り、$v^n$ の冪の読み出しを使い回します。重なった零点をたどる段も、たどる点を 8 つずつ並べて回します。たどる点のべき $\mathrm{root}^{base}$ は、$\mathrm{root}^{2^i}$ の表を 2 進の桁で混ぜて 8 レーンで求めます。零点の判定は 8 レーンの比較で行い、評価の値は $2P$ 未満のことがあるので 0、$P$、$2P$ の 3 つと比べます。$x A'$ と $B$ の評価は 1 つのループで回し、$V^t$ の読み出しを共有します。Library Checker の最速の提出 (409630) と同じ作りです。
- スカラーの核では、coset を 1 つずつ畳み、核の `dft` で変換します。畳む所は、u128 を使わない Shoup と Montgomery の掛け算で書きます。GCC の `-O2` はこの繰り返しをベクトルにしないので、この関数だけ O3 で組みます。

どちらも、$A_k$ に零点の無い coset (8 つ並べるときは 8 つとも零点の無い組) では、$x A_k'$ と $B$ を評価しません。単根から戻す $z A'(z) / B(z)$ の逆元は、最後にまとめて 1 回の逆元で求めます。

$l$ は、$|H| = \mathrm{odd} \cdot 2^l \ge 4(N + 1)$ を満たす最小の値と、$\mathrm{bit\_width}(N) - 3$ の大きい方です。後者は Library Checker の最速の提出 (409630) と同じ選び方で、根 1 つあたりの $H$ の点が 15 個ほどになり、2 乗で同じ点に落ちる根が減ります。次数 $N$ の $f$ に、Graeffe の段と $H$ の上の評価で $O(M(N) \log p + \mathrm{odd} \cdot N)$、重なった零点の処理で $O(T N \log p)$ の時間がかかります。$M(N)$ は畳み込みの時間、$T$ は重なった零点の数で、$T$ が小さいほど速くなります。

この道は、`Z` が `ZMod<P>` で $P$ がコンパイル時の定数、$P - 1$ が $2^{20}$ で割り切れ (NTT の核が使える法)、上の $l$ が 20 以下で $k = m - l$ が 1 以上のときに通ります。

### Cantor–Zassenhaus (それ以外の法)

$p$ が奇数なら、$h = x^{(p-1)/2} \bmod f$ を作り、$\gcd(f, h - 1)$ と $\gcd(f, h + 1)$ で 0 でない根を平方剰余とそうでないものに分けます。それぞれを、乱択の $a$ による $\gcd(g, (x + a)^{(p-1)/2} - 1)$ で 1 次になるまで割ります。$p = 2$ なら、0 と 1 を代入して調べます。

冪は $f$ を法とする 2 乗の繰り返しです。積は `convolve_naive` と同じ AVX2 の核で、剰余は $\mathrm{rev}(f)^{-1} \bmod x^{N-1}$ を先に作っておく Barrett の方法 (積の下半分 2 回) で求めます。次数 $N$ の $f$ に $O(N^2 \log p)$ の時間がかかります。

## 参考

手元 (Apple M2) で、Graeffe の段を `graeffe` にし、畳む所をベクトルにし、$l$ の選び方を替えた形は、前の形に対して重いケースで 1.4〜2.2 倍速くなりました (いちばん重い max_random_05 が 15.5 ms から 7.4 ms)。重根の多いケース (max_random の奇数番) では、重なった零点をたどる処理が時間の半分ほどを占めます。

それより前の形の値です。procon-judge の yosupo-polynomial-root-finding ($N \le 4000$、mod 998244353) の run 48070767810 で、36 ケースの algo 時間の最大は、x64-gcc (AMD EPYC 7763) が 20.0 ms (Cantor–Zassenhaus の形は 183.2 ms)、x64-clang が 19.4 ms (154.2 ms)、arm-clang (Neoverse-N2) が 21.1 ms (329.8 ms)、arm-gcc が 41.1 ms (1333.9 ms) でした。

procon-judge の yosupo-polynomial-root-finding ($N \le 4000$、mod 998244353) の run 53315302269 (Xeon 6973P-C、同じ束の x64-gcc) では、上の 3 つを入れた形が最大 2.2 ms、合計 27.4 ms、前の形が 2.4 ms と 27.9 ms でした (写し 409630 は 2.0 ms と 26.5 ms)。
