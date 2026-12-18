---
title: 2 進の逆元と Montgomery の還元の核 (数論の共通の部品)
documentation_of: ../../neo/base/core/nt/inv64.hpp
---

数論のヘッダ 4 本が使う、奇数の 2 進の逆元と Montgomery の還元の核です。公開の名前ではありません。

```cpp
namespace inv64_internal {
constexpr unsigned long long inv64(unsigned long long n);
constexpr unsigned long long redc(unsigned long long v, int c, unsigned long long M, unsigned long long Minv);
}
```

`inv64(n)` は、奇数の `n` の逆元 $n^{-1} \bmod 2^{64}$ を返します。$n$ の下位ビットから Newton 法で正しい桁を倍にし、4 回の段で 64 bit ぶんを求めます。

`redc(v, c, M, Minv)` は、$v 2^{-c} \bmod M$ を $[0, M]$ で返します。$0 \le c \le 64$、$v \le M$、$M$ は奇数で、`Minv` は $M^{-1} \bmod 2^{64}$ です。

[inv_gcd](inv_gcd.md)、[is_prime](is_prime.md)、[stern_brocot](stern_brocot.md)、[factorize](../../../algo/compute/nt/factorize.md) の 4 本が、内部の名前空間から `using inv64_internal::inv64;` で使います。このうち inv_gcd と stern_brocot は、`using inv64_internal::redc;` も使います。4 本に同じ本文の `inv64` が、2 本に同じ本文の `redc` があったので、ここに 1 つにまとめました。

ZMod.hpp に同じ本文の写しがある。直すときは両方を直す。ZMod を読む提出を測り直さないよう、ZMod は写しのまま残しています。
