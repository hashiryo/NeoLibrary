---
title: 多倍長整数の積
documentation_of: ../../neo/base/core/nt/bigint_mul.hpp
---

多倍長整数の 2 本 ($10^9$ 進法の [BigInt](BigInt.md) と $2^{32}$ 進法の [BinaryBigInt](BinaryBigInt.md)) が共通で使う、桁の列どうしの積です。公開の名前ではありません。

```cpp
namespace bigint_mul_internal {
template <u64 BASE> std::vector<u32> mul(const std::vector<u32>& a, const std::vector<u32>& b);
}
```

`a` と `b` は、`BASE` 進法の桁を下位から並べた列です。積を同じ並びで返し、最上位の 0 は落とします。`a` と `b` に同じ変数を渡すと 2 乗として求めます。

- 短い側が 64 桁までは素朴な積です。
- それより長いときは、3 本の NTT の素数で畳み込みの係数を求めます ([crt.hpp](../convolve/crt.md) の `conv_at`)。$10^9$ 進法の桁は $2^{30}$ 未満なので、どの素数にもそのまま渡します。$2^{32}$ 進法の桁は、素数ごとに剰余を取ってから渡します。
- 係数は、混合基数の桁で $x = c_0 + c_1 q_0 + c_2 q_0 q_1$ と表します。$q_0 q_1$ を `BASE` で割った商と余りを使い、$x$ を下の $l$ と上の $h$ に分けます ($x = l + h \cdot \mathrm{BASE}$)。どちらも $2^{63}$ 未満なので、桁上げは 64 bit の割り算だけで済みます。

係数の上界 $\min(n, m) (\mathrm{BASE} - 1)^2$ は、3 本の素数の積 (約 $2^{89.3}$) 未満でなければなりません。$2^{32}$ 進法では短い側が $2^{25}$ 桁まで覆うので、先に効くのは変換の長さの上限 (積が $2^{23}$ 桁) のほうです。
