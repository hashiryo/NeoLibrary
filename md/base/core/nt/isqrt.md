---
title: 整数の平方根と立方根の核 (数え上げの共通の部品)
documentation_of: ../../neo/base/core/nt/isqrt.hpp
---

整数の平方根 $\lfloor\sqrt n\rfloor$ と立方根 $\lfloor\sqrt[3]{n}\rfloor$ の核です。公開の名前ではありません。u64 の全域 ($0 \le n \le 2^{64}-1$) で正しい値を返します。

```cpp
namespace isqrt_internal {
[[gnu::always_inline]] inline constexpr unsigned long long isqrt(unsigned long long n);
[[gnu::always_inline]] inline constexpr unsigned long long icbrt(unsigned long long n);
}
```

実行時は、double の `std::sqrt` と `std::cbrt` で見積もった値を、128 bit の積で前後から直します。定数評価では `std::is_constant_evaluated()` で分け、Newton 法で求めます。どちらも `u64` の全域で正しい値を返します。

写しを持っていた 8 本のヘッダが、内部の名前空間から `using isqrt_internal::isqrt;` (立方根も要るヘッダは `using isqrt_internal::icbrt;` も) で使います。[quotient](quotient.md)、[DirichletSeriesQuotient](DirichletSeriesQuotient.md)、[prime_pi](../../../algo/count/nt/prime_pi.md)、[mertens](../../../algo/count/nt/mertens.md)、[squarefree](../../../algo/count/nt/squarefree.md)、[divisor_count_sum](../../../algo/count/nt/divisor_count_sum.md)、[sigma_sum](../../../algo/count/nt/sigma_sum.md)、[factorize](../../../algo/compute/nt/factorize.md) の 8 本です。このほか [sum_on_primes](../../../algo/count/nt/sum_on_primes.md) も `isqrt` を使います。`DirichletSeriesQuotient` は、もと static メンバだった `isqrt` を消し、内部の名前空間 `dsq_internal` に `using isqrt_internal::isqrt;` を置いて、クラスの中から `dsq_internal::isqrt` を呼びます。

はじめは squarefree、divisor_count_sum、sigma_sum の 3 本が同じ本文を持っていたので、ここに 1 つにまとめました。1 つにまとめるまでは、squarefree に `[[gnu::always_inline]]` が付いていませんでした。
