---
title: Fibonacci 探索 (整数)
documentation_of: ../../neo/algo/optimize/search/fibonacci_search.hpp
---

区間 [l, r] の整数の上で、f の極小点か極大点を 1 つ求めます。f の評価は O(log(r - l)) 回です。

```cpp
template <bool MAX = false, class F> auto fibonacci_search(const F& f, long long l, long long r);
```

`MAX = true` で極大点、既定は極小点です。返すのは (x, f(x)) の組です。単峰な f なら最小点 (最大点) になります。

単峰でない f でも、[l, r] の外を +∞ (MAX = true では −∞) とみなした f の極小点 (極大点) を 1 つ返します。f は [l, r] の外では呼びません。

f を呼ぶ回数は、N = r - l + 1 として、F_{k+2} >= N + 1 となる最小の正整数 k 以下です。これは最悪の場合に最適な回数です (AtCoder Algorithm Lectures の「極値探索アルゴリズム」6.3 節)。

## 使い方

```cpp
// 凹な f の最大を [0, 2e9] で探す
auto [x, fx] = fibonacci_search<true>(f, 0, 2000000000LL);
```

実数の上で探すときは [golden_search](golden_search.md) を使います。周期 n の数列の上で探すときは [periodic_local_min](../../../base/core/util/periodic_search.md) を使います。
