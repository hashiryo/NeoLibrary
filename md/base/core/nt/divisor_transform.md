---
title: 約数と倍数の変換
documentation_of: ../../neo/base/core/nt/divisor_transform.hpp
---

添字 $1$ から $n - 1$ が値の配列 (添字 0 は使わない) の上で、約数と倍数のゼータ変換とメビウス変換、lcm と gcd の畳み込みを行います。

```cpp
template <class T> void divisor_zeta(std::vector<T>& a);
template <class T> void divisor_mobius(std::vector<T>& a);
template <class T> void multiple_zeta(std::vector<T>& a);
template <class T> void multiple_mobius(std::vector<T>& a);
template <class T> std::vector<T> lcm_convolve(std::vector<T> a, std::vector<T> b);
template <class T> std::vector<T> gcd_convolve(std::vector<T> a, std::vector<T> b);
```

4 つの変換は、配列の値をその場で置き換えます。

- `divisor_zeta(a)`: $g(n) = \sum_{m \mid n} a(m)$
- `divisor_mobius(a)`: $a(n) = \sum_{m \mid n} h(m)$ となる $h$ ($\sum$ の逆)
- `multiple_zeta(a)`: $g(n) = \sum_{n \mid m} a(m)$
- `multiple_mobius(a)`: $a(n) = \sum_{n \mid m} h(m)$ となる $h$

`lcm_convolve(a, b)` は $c(n) = \sum_{\mathrm{lcm}(i, j) = n} a(i) b(j)$、`gcd_convolve(a, b)` は $c(n) = \sum_{\gcd(i, j) = n} a(i) b(j)$ を返します。2 つの列の長さが違うときは、短いほうを 0 で埋めて長いほうにそろえます。どちらもゼータ変換を 2 本にかけて積を取り、メビウス変換で戻します。

$N$ を長いほうの長さとして、どれも $O(N \log \log N)$ です。素数 $p$ ごとに $p$ の倍数を足していく走査で、添字を 2 本進めるので掛け算をしません。素数は `enumerate_primes` で 1 回だけ作ります。

## 例

```cpp
// a(d) = d として、g(n) = sum_{d | n} d (= sigma(n)) を作る
std::vector<long long> a(N + 1);
for(int i= 1; i <= N; ++i) a[i]= i;
divisor_zeta(a);
```

```cpp
// ZMod<998244353> の列の lcm の畳み込み
auto c= lcm_convolve(a, b);
```

## 前提と計算量

`T` は `+=` と `-=` を持ち、畳み込みでは `*=` も持つ型です。添字 0 の値は変換では触らず、畳み込みでは掛け算だけします。配列の長さは $2^{32}$ 以下で使ってください (素数の列挙が `unsigned` を受けるため)。

今の Library の `number_theory/tables.hpp` と同じ名前と口です。今の Library は `return divisor_mobius(a), a;` のようにコンマ式で返していて、戻り値がコピーになっていました。`lcm_convolve` と `gcd_convolve` は、ゼータ変換を 2 本にかける間に素数の列を作り直さず、1 回だけ作ります。
