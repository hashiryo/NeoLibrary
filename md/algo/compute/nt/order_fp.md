---
title: 乗法の位数 (素数 mod)
documentation_of: ../../neo/algo/compute/nt/order_fp.hpp
---

素数 $p$ を法とする元の乗法の位数を返します。constexpr で作れます。

```cpp
class OrderFp {
 constexpr explicit OrderFp(unsigned long long p);  // p は素数、2 <= p < 2^64
 constexpr unsigned long long operator()(unsigned long long x) const;  // x^k ≡ 1 となる最小の k。x ≡ 0 なら 0
 constexpr unsigned long long primitive_root() const;
};
```

$p - 1$ を `Factors` (constexpr の因数分解) で分解し、位数の候補 $p - 1$ から素因数 $q$ を 1 つずつ落とせるか試します。$x^{(p-1)/q} \equiv 1$ なら位数を $q$ で割れるので、割れなくなるまで繰り返します。累乗は Montgomery で、$p < 2^{64}$ でも桁あふれしないように和を 128 bit で取ります。`primitive_root()` は位数 $p - 1$ の元を小さい方から探します。

前計算は $p - 1$ の因数分解で、1 回の問いは素因数の指数の和だけ累乗します ($O(\log^2 p)$ ほど)。$p - 1$ の因数分解が小さい素因数だけで済むなら、定数評価でも使えます。

今の Library の `OrderFp` も constexpr で、位数を素因数の積の二分木でまとめて求めます。neo は素因数を 1 つずつ試す形です。`self-constexpr-orderfp` (998244353 の位数の 4 つと原始根 3 を static_assert で確かめる) は、どちらも実行時は 0 ms で、constexpr の評価の費用はコンパイルの時間に出ます。手元の Apple M2 Max のコンパイルは neo が 616 ms、Library が 1767 ms でした。実行時の 64 bit の素数 14 個の位数 (`self-nt-order-fp`) は、neo が 75 ms、Library が 74 ms で同じでした。
