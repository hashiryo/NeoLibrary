---
title: 階乗と二項係数 (素数 mod)
documentation_of: ../../neo/base/core/nt/factorial.hpp
---

素数 $p$ を法とする階乗と、その逆元の表を持ちます。

```cpp
template <class Z> struct Factorial {
 explicit Factorial(int n = 0);
 void ensure(int n);
 Z fact(int n);
 Z finv(int n);
 Z inv(int n);  // 1 <= n
 Z nPr(int n, int r);
 Z nCr(int n, int r);
 Z nHr(int n, int r);
};
```

`Z` は `ZMod` です。法が素数で、$0 \le n < p$ の範囲で使います。$n \ge p$ では階乗が 0 になり、`nCr` は Lucas の定理が要ります。`r < 0` と `n < r` では 0 を返します。

表は `fac` と `ifac` の 2 本です。`ifac[n] = fac[n]^{-1}` を 1 回の逆元で作り、下向きの掛け算で `ifac[0]` まで埋めます。`ensure` は足りない分だけを延ばし、前の表はそのまま使います。負の `n` は `ensure` の先頭の assert で止まります (`fact` と `finv` は `0 \le n`)。今の Library の `FactorialPrecalculation` は `F::fact(n)` のように static に使いますが、`Factorial` は `Factorial<Z> f(n);` と実体を作って `f.fact(k)` と呼びます。今の Library の版は `iv`、`fct`、`fiv` の 3 本を持ち、`fiv` を 1 つずつ `inv(k)` を掛けて作ります。2 本にするとメモリが 3 分の 2 になり、`fiv` の作り方も掛け算だけになります。

`ensure(n)` は $O(n)$、各問いは $O(1)$ です。

procon-judge の `yosupo-binomial-coefficient-prime-mod` ($T = 10^6$、$n \le 10^7$) の手元の Apple M2 Max の最大ケースで、新しい実装は 3.40 s、87 MB、今の Library は 4.33 s、281 MB でした (raw のプロセス時間とピーク RSS)。CI の同じ CPU モデル (Intel Xeon 6975P-C) の x64-gcc では、新しい実装が 252 ms、87 MB、今の Library が 559 ms、150 MB でした。

`self-nt-factorial-fixed` ($N = 10^7$、$Q = 10^6$、法 998244353) で、法を型の定数にした `ZMod<998244353>` と、実行時に `set_mod` で決める `ZMod<0>` を書き比べています。手元の Apple M2 Max は、最大ケースで型の定数が 294〜303 ms、99.6 MB、実行時の法が 292〜328 ms、99.6 MB、今の Library が 544〜548 ms、230 MB でした (2 回の測定の幅)。法を定数にした差は測定のばらつきと同じくらいで、今の Library との差 (1.8 倍とメモリ 4 割) は表を 2 本にしたことによるものです。 CI (x64 は AMD EPYC 7763、arm は Neoverse-N2) でも、最大ケースで型の定数が x64-gcc 289 ms、91 MB に対し今の Library が 497 ms、153 MB、x64-clang 307 ms 対 477 ms、arm-gcc 238 ms 対 497 ms、arm-clang 252 ms 対 468 ms でした。
