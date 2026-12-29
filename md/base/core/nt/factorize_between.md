---
title: 区間の整数の素因数分解
documentation_of: ../../neo/base/core/nt/factorize_between.hpp
---

$lo \le x \le hi$ の全部の整数をまとめて素因数分解し、素因数べきごとに関数を呼びます。

```cpp
template <class F> void factorize_between(unsigned long long lo, unsigned long long hi, F&& f);
// 1 <= lo <= hi < 2^64。f(i, p, e) は、x = lo + i を p^e がちょうど割ることを表す
```

`f(i, p, e)` の `i` は $x - lo$、`p` は素数 (`unsigned long long`)、`e` は指数です。同じ `x` の呼び出しは `p` の小さい順になります。違う `x` の呼び出しがどの順で混ざるかは決まっていません。$x = 1$ では呼びません。

```cpp
std::vector<int> d(hi - lo + 1, 1);  // 約数の個数
factorize_between(lo, hi, [&](std::size_t i, unsigned long long, int e) { d[i] *= e + 1; });
```

数ごとの素因数の列が要るときは、`std::vector<std::vector<std::pair<unsigned long long, int>>>` に `f` の中で足します。

時間は $\sqrt{hi}$ 以下の素数の列を作る分と、区間の長さ $n$ に対して $O(n \log \log hi)$ ほどです。メモリは素数 1 個あたり 28 byte と、区画 ($2^{16}$ 個か素数の数の大きいほう) の 8 byte ずつです。$n$ が $\sqrt{hi} / 4096$ より小さいときは、素数の列を作らずに 1 個ずつ [`Factors`](factors.md) で分解します。

区間の素数だけが要るときは [`enumerate_primes_between`](range_primes.md)、1 個の数の分解は [`Factors`](factors.md) か [`factorize`](../../../algo/compute/nt/factorize.md) を使います。

## 中身

区間を区画に分け、区画ごとに $\sqrt{hi}$ 以下の素数で篩います。奇数の素数 $p$ で割り切れるかと商は、剰余の割り算を使わず、$p$ の $2^{64}$ を法にした逆元を掛けて求めます。$r p^{-1} \bmod 2^{64}$ が $\lfloor (2^{64} - 1) / p \rfloor$ 以下なら $r$ は $p$ で割り切れ、その値が商です。2 は末尾の 0 の数で割ります。全部の素数で割ったあとに 1 より大きく残った数は、$\sqrt{hi}$ より大きい素数です。

手元 (Apple M2 Max) では、1 個ずつ `Factors` で分解すると 1 個あたり 2.4 $\mu$s ほど、素数の列を作る分は $\sqrt{hi}$ の 1 あたり 0.6 ns ほどで、切り替えの境目はこの 2 つが釣り合う所です。$hi = 10^{12}$ から $n = 3906$ 個なら篩が 0.6 ms、1 個ずつが 8.5 ms、$hi = 10^{16}$ から $n = 390625$ 個なら 66 ms と 3.7 s でした。
