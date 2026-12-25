---
title: Dirichlet 積の累積和 (商の列の上、速い版)
documentation_of: ../../neo/base/core/nt/DirichletPrefixSums.hpp
---

Dirichlet 積の累積和を、商の列 $Q_n = \{\lfloor n/i \rfloor\}$ の上だけで求めます。[DirichletSeriesQuotient](DirichletSeriesQuotient.md) と同じ問題を解き、CI の x64 で 2〜3 割速く、割り算 (`divide`) も持ちます。

```cpp
template <class T> class DirichletPrefixSums;             // 可換環 T。T{} が 0、T{1} が 1
template <std::uint32_t Mod = 998244353> class DirichletPrefixSumsMod;  // 0 以上 Mod 未満の uint32_t (2 <= Mod <= 2^30)
// どちらも
explicit DirichletPrefixSums(std::uint64_t n);            // n >= 1
std::uint64_t n() const, size() const, quotient(std::uint64_t j) const;
std::optional<std::uint64_t> index_of(std::uint64_t x) const;
std::vector<T> convolution(std::span<const T> f, std::span<const T> g) const;  // f * g の累積和
std::vector<T> divide(std::span<const T> h, std::span<const T> g, T inv_g1) const;  // h = f * g の f
std::vector<T> inverse(std::span<const T> g, T inv_g1) const;           // g の逆元
// Mod 版は inv_g1 (g(1) の逆元) を省ける。逆元が無ければ domain_error
```

入出力は、$Q_n$ を昇順に並べた累積和の表 (長さ `size()`) です。積、商、逆元はどれも $O(n^{2/3})$ 回の環の演算と $O(\sqrt n)$ の作業領域です。Mod 版は x86-64 の gcc と clang で、CPU が AVX2 に対応していれば AVX2 を使います。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Math/Dirichlet_Prefix_Sums.cpp` (CC0-1.0) の写しです。方式は [DirichletSeriesQuotient](DirichletSeriesQuotient.md) と同じく、$a < b \le \sqrt{n/a}$ の組ごとに $t = \lfloor n/(ab) \rfloor$ を 3 か所で共有する形です。写すときに、名前空間を外し (内部は `dirichlet_prefix_sums_internal`)、AVX2 の道を clang でも使うようにしました (元は gcc だけ)。入力の検査は `NDEBUG` のときに省きます。中のコメントと書式は元のままです。

procon-judge の CI (x64、Xeon 6975P-C) で、Library Checker のケースの最大は次のとおりでした。

| 問題 | この型 (gcc / clang) | DirichletSeriesQuotient (gcc / clang) |
| --- | --- | --- |
| dirichlet_convolution_and_prefix_sums | 252 / 261 ms | 325 / 317 ms |
| dirichlet_inverse_and_prefix_sums | 262 / 260 ms | 316 / 311 ms |
