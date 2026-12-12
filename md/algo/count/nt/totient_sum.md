---
title: トーシェントの和
documentation_of: ../../neo/algo/count/nt/totient_sum.hpp
---

$\Phi(N) = \sum_{i \le N} \varphi(i)$ を求めます。

```cpp
unsigned __int128 totient_sum(unsigned long long N);
```

$N < 2^{50}$ を受け、範囲の外は assert で止めます。$\Phi(N)$ は $N = 10^{10}$ で $2^{64}$ を超えるので、unsigned __int128 で丸めずに返します。法での余りが欲しいときは、返り値を割ってください。$\Theta(N^{2/3})$ 時間と $\Theta(N^{1/2})$ の場所で求めます。

$\Phi(N) = (1 + \sum_{d \le N} \mu(d) \lfloor N/d \rfloor^2) / 2$ を、mertens と同じ手順で作る Mertens 関数の床の値から求めます。$d \le \sqrt{N}$ は $\mu(d)$ を直に足し、それより大きい $d$ は $\lfloor N/d \rfloor$ ごとにまとめます。procon-judge の yosupo-sum-of-totient-function ($N \le 10^{10}$) では、x64 の CI のランナーで最大 12 ms ほどでした。今の Library の multiplicative_sum の 11 倍ほどの速さです。

## 商の列の上で Φ をまとめて作る

$\lfloor N/d \rfloor$ ($d = 1, \dots, N$) のすべての値の $\Phi$ が要るときは、[Dirichlet 級数](../../../base/core/nt/DirichletSeries.md) の `get_phi` を使います。

```cpp
#include "neo/base/core/nt/DirichletSeries.hpp"
#include "neo/base/core/nt/quotient.hpp"

const unsigned long long N = 235711131719ull;
const auto phi = get_phi<unsigned __int128>(N);  // N の商の列の上に Φ を作る
unsigned __int128 s = 0;
for_each_quotient(N, [&](unsigned long long q, unsigned long long l, unsigned long long r) {
  s += phi.sum(q) * ((unsigned __int128)r * (r + 1) / 2 - (unsigned __int128)l * (l + 1) / 2);
});
```

`get_phi<T>(N)` は $N$ の商の列 $\{\lfloor N/j \rfloor\}$ のすべての点に $\Phi$ を置いた `DirichletSeries` を返し、`sum(q)` で引けます。$N < 2^{53}$ で、計算量は $\Theta(N^{2/3} \log^{1/3} N)$、記憶は $N = 2.35 \times 10^{11}$ で 110 MB ほどです。手元の M2 Max で $N = 2.35 \times 10^{11}$ の `get_phi` は 1.2 s、そこから $G(N) = \sum_d d \Phi(\lfloor N/d \rfloor) - N(N+1)/2$ を出す全体で 1.3 s ほどでした (2026-12-12、load average 13)。procon-judge の luogu-SP19985 (GCDEX2) の lib-neo がこの形を使っています。問いが複数あるときは、問いの $N$ ごとに 1 つ作ります。

`DirichletSeriesQuotient` も商の列の上で計算しますが、`inv()` が `T::inv()` を要求するので `ZMod` 専用で、整数の $\Phi$ は作れません。
