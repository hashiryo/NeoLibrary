---
title: 素因数分解 (constexpr)
documentation_of: ../../neo/base/core/nt/factors.hpp
---

$n < 2^{64}$ の素因数分解を、$(\text{素数}, \text{指数})$ の組で素数の昇順に固定長の配列へ入れる constexpr の型です。

```cpp
struct Factors {
 constexpr explicit Factors(unsigned long long n);
 constexpr int size() const;
 constexpr std::pair<unsigned long long, int> operator[](int i) const;
 constexpr const std::pair<unsigned long long, int>* begin() const;
 constexpr const std::pair<unsigned long long, int>* end() const;
};
constexpr unsigned long long totient(const Factors& f);  // phi(n)
constexpr unsigned long long totient(unsigned long long n);
constexpr unsigned long long lambda_like(unsigned long long m);
```

97 までで試し割りしてから、残りの合成数から因数を Pollard rho で 1 つずつ取り出します。rho は Brent の形で、差の積を $n^{1/5}$ 個ほどまとめてから gcd を 1 回だけ呼びます。掛け算は Montgomery (128 bit の積) で、素数の判定は `is_prime` の BPSW です。どれも constexpr なので、型や定数の計算にも使えます。

`totient` は $\varphi(n)$ です。`lambda_like` は、$2^e$ を $e \le 3$ なら $\varphi(2^e)$、$e \ge 4$ なら $\lambda(2^e) = 2^{e-2}$、奇数の素数べきを $\varphi(p^e)$ として、素数べきごとの値を lcm で束ねた値です。テトレーションの指数の法と、`ModIntExp` の指数の法に使います。

組は 16 個で、64 bit の数の素因数は 15 個までなので足ります。今の Library の `Factors` と同じ算法で、neo では素数判定と gcd を base のものに替え、Montgomery を 128 bit の積の 1 本にまとめました。区間の整数をまとめて分解するなら [factorize_between](factorize_between.md) を使います。

`Factors` は、定数評価と 1,000 未満の数の分解に使います。実行時に分解するなら、[factorize](../../../algo/compute/nt/factorize.md) のほうが速いです。手元 (M2) で乱数を分解すると、1 個あたり、1,000 未満で 0.09 us と 0.23 us、$10^6$ 未満で 0.49 us と 0.25 us、$10^{18}$ 未満で 20 us と 7.7 us でした (前が `Factors`)。

定数評価では、2 つの大きい素数の積 (10^9 どうしの積など) は rho の回数が多く、判定サイトの constexpr の上限 (GCC の `-fconstexpr-ops-limit` が 2M、Clang の `-fconstexpr-steps` が 524288) を超えます。定数評価には `p - 1` の分解のような小さい数を使い、大きい数は実行時に分解してください。

procon-judge の `self-constexpr-factors` で、$60$ の分解、並べ替え、`totient(100)`、`lambda_like(998244353)` を static_assert で、rho の道を通る 2 つの素数の積を実行時の assert で確かめています。乱択 2 万個と 64 bit の難しい数 (最大の 64 bit 素数、2 つの素数の積、$2^{61} - 1$) で `factorize_pairs` と一致することも手元で確かめました。
