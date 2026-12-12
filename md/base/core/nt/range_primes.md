---
title: 区間の素数の列挙
documentation_of: ../../neo/base/core/nt/range_primes.hpp
---

$lo \le p \le hi$ の素数を小さい順にすべて返します。

```cpp
std::vector<unsigned long long> enumerate_primes_between(unsigned long long lo, unsigned long long hi);
```

$0 \le lo \le hi \le 10^{12}$ を受け、両端を含みます。$lo < 2$ は 2 に直し、$lo > hi$ では空を返します。$10^{12}$ まで受けるのは、基底にする $\sqrt{hi}$ 以下の素数が $10^6$ 以下に収まり、区間の値と幅が 64 bit で扱えるためです。名前は「$A$ 個おき」を返す `enumerate_primes(N, A, B)` と紛れないよう、`between` を付けています。

幅 $hi - lo + 1$ を 65536 ずつの区画に分け、$\sqrt{hi}$ 以下の素数の倍数を消します。基底の素数は `enumerate_primes` (30 の車輪の篩) で作ります。計算量は、区画の数を $B$ として $O(B \pi(\sqrt{hi}) + (hi - lo + 1) \log\log hi)$ です。篩の作業領域は区画の 64 KB と基底の素数列だけで、幅によらず一定です。返す列は、入る素数の数だけ増えます。

各区画では、基底の素数 $p$ ごとに、$p^2$ と区画の先頭以上の最小の $p$ の倍数の大きい方から、区画の終わりまで $p$ ずつ進んで消します。$p^2$ より小さい倍数は小さい素数の倍数として先に消えているので、$p^2$ から始めます。`enumerate_primes_between(1, 10)` は 2、3、5、7 を返し、`enumerate_primes_between(999999000000, 1000000000000)` はその区間の 36400 個の素数を返します。

同じ幅の区間を何度も篩うときは、呼び出しごとに基底の素数を作り直します。$n \le 10^9$ の幅 $10^5$ の区間 10 組 (spoj-PRIME1 の形) では、基底の作り直しを含めて 10 組で 3.4 ms ほど、1 組 0.34 ms ほどです (手元の Apple M2 Max、区間の篩は 1 バイト 1 数の表で行います)。
