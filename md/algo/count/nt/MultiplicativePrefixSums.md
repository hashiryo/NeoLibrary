---
title: 乗法的関数の累積和 (商の列の上)
documentation_of: ../../neo/algo/count/nt/MultiplicativePrefixSums.hpp
---

乗法的関数 $f$ の累積和と、素数の上の重みの累積和を、商の列 $Q_n = \{\lfloor n/i \rfloor\}$ の上で求める型です。$N$ までの和だけが要るときは、これを中で使う [sum_on_primes](sum_on_primes.md) の `multiplicative_sum` のほうが短く書けます。

```cpp
class MultiplicativePrefixSums {
 explicit MultiplicativePrefixSums(std::uint64_t n);  // n >= 1
 std::uint64_t n() const;
 std::uint64_t size() const;                          // Q_n の要素の数
 std::uint64_t quotient(std::uint64_t j) const;       // Q_n を昇順に並べた j 番目 (0 始まり)
 std::optional<std::uint64_t> index_of(std::uint64_t x) const;
 std::vector<std::uint64_t> prime_counts() const;     // 各 x ∈ Q_n 以下の素数の個数
 template <class W, class P> auto prime_prefix_sums(const W& weight, const P& prefix) const;     // 各 x で Σ_{p ≤ x} weight(p)
 template <class T, class F> std::vector<T> prefix_sums(std::vector<T> prime_sums, F prime_power) const;  // 各 x で Σ_{i ≤ x} f(i)
 template <class T, class F> T prefix_sum(const std::vector<T>& prime_sums, F prime_power) const;              // Σ_{i ≤ n} f(i)
};
template <class T, std::size_t ND> struct PrimePowerSums;  // 続いた ND 個の次数の累乗和の組 (std::array<T, ND> v)
```

- `prime_prefix_sums` の `weight` は完全乗法的な関数 ($p^k$ など) で、`prefix(x)` は $\sum_{i \le x} \mathrm{weight}(i)$ を返します。
- `prefix_sums` と `prefix_sum` の `prime_sums` は、各 $x \in Q_n$ 以下の素数での $f$ の和の表 (昇順) です。`prime_power(p, e)` は $f(p^e)$ を返します。$f(1) = 1$ であることが要ります。
- 値の型 `T` は `T{}` が 0、`T{1}` が 1 で、`+`、`-`、`*` ができ、`+=` か `-=` の一方を持ちます。素数の個数と和のように 2 本の表をまとめて扱うときは、成分ごとに演算する組の型 (下の例の `PrimePowerSums<Z, 2>`) を渡すと、1 回の篩で両方が求まります。成分の型には `==` も要ります。
- 集計はどれも $O(n^{3/4} / \log n)$、作業領域は $O(\sqrt n)$ です。

## 例

$f(p^e) = a e + b p$ の $n$ までの和 (Library Checker の sum_of_multiplicative_function) です。

```cpp
using Z = ZMod<469762049>;
using P = PrimePowerSums<Z, 2>;  // (素数の個数, 素数の和) を 1 回の篩で求める組
const MultiplicativePrefixSums s(n);
const auto ps = s.prime_prefix_sums([](std::uint64_t p) { return P({Z(1), Z(p)}); },
                                    [](std::uint64_t x) { const Z v(x); return P({v, v * (v + Z(1)) / Z(2)}); });
std::vector<Z> g;
for (const auto& e : ps) g.push_back(a * e.v[0] + b * e.v[1]);
const Z answer = s.prefix_sum(g, [&](std::uint64_t p, unsigned e) { return a * Z(e) + b * Z(p); });
```

`PrimePowerSums<T, ND>` は NeoLibrary で足した組の型です。重みの先頭が 1 なら、その成分の掛け算を省くので、成分ごとに素直に掛ける組より、CI の x64 で $n = 10^{13}$ が 2 割ほど速くなります (EPYC 9V74 の gcc で 2191 → 1723 ms、元の提出は 1667 ms)。

## 中身と出典

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Math/Multiplicative_Prefix_Sums.cpp` (CC0-1.0) の写しです。Library Checker の sum_of_multiplicative_function_large の [426913](https://judge.yosupo.jp/submission/426913) (2026-12-24、1355 ms) が使っています。方式は Lucy の篩と簡略化した min_25 の篩 ([ABC370 の解説](https://atcoder.jp/contests/abc370/editorial/10906)) で、小さい素因数を切り離して総和を求めます ([420132](https://judge.yosupo.jp/submission/420132))。

写すときに、名前空間 `sirkit` を外し、入力の検査を例外から `assert` にしました。$\sqrt n$ 以下の素数は [enumerate_primes](../../../base/core/nt/enumerate_primes.md) で求め、大きい表には huge page を頼みます。元の提出のとおり、gcc ではこのヘッダの中だけ `-O3` にします。中のコメントは元のまま英語で、書式も元のままです。

手元 (Apple M2) の $n = 10^{13}$ で、値の型を NeoLibrary の `ZMod` にしても 1225 ms で、元の Montgomery の剰余の型 (1188 ms) とほぼ同じでした。
