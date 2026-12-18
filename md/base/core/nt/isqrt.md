---
title: 整数の平方根と立方根の核 (数え上げの共通の部品)
documentation_of: ../../neo/base/core/nt/isqrt.hpp
---

整数の平方根 $\lfloor\sqrt n\rfloor$ と立方根 $\lfloor\sqrt[3]{n}\rfloor$ の核です。公開の名前ではありません。u64 の全域 ($0 \le n \le 2^{64}-1$) で正しい値を返します。

```cpp
namespace isqrt_internal {
[[gnu::always_inline]] inline unsigned long long isqrt(unsigned long long n);
[[gnu::always_inline]] inline unsigned long long icbrt(unsigned long long n);
}
```

double の `std::sqrt` と `std::cbrt` で見積もった値を、128 bit の積で前後から直します。2 つの値がずれることはなく、`u64` の全域で使えます。[divisor_count_sum](../../../algo/count/nt/divisor_count_sum.md)、[sigma_sum](../../../algo/count/nt/sigma_sum.md)、[squarefree](../../../algo/count/nt/squarefree.md) が内部の名前空間から `using isqrt_internal::isqrt;` と `using isqrt_internal::icbrt;` で使います。

3 つのヘッダが同じ本文を持っていたので、ここに 1 つにまとめました。1 つにまとめるまでは、squarefree に `[[gnu::always_inline]]` が付いていませんでした。
