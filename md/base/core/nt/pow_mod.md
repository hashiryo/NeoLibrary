---
title: 累乗の核 (多倍長整数の共通の部品)
documentation_of: ../../neo/base/core/nt/pow_mod.hpp
---

多倍長整数の 2 本 (10^9 進法の [BigInt](BigInt.md) と 2^32 進法の [BinaryBigInt](BinaryBigInt.md)) が、Garner の定数を作るのに使う累乗です。公開の名前ではありません。

```cpp
namespace pow_mod_internal {
constexpr unsigned long long pow_mod(unsigned long long a, unsigned long long e, unsigned long long p);
}
```

$a^e \bmod p$ を繰り返し二乗法で求めます。2 つの多倍長整数のヘッダが同じ 8 行を持っていたので、ここに 1 つにまとめました。どちらのヘッダも、内部の名前空間から `using pow_mod_internal::pow_mod;` で使います。
