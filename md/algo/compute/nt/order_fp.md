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
 constexpr const Factors& factors() const;  // p - 1 の素因数分解
};
```

$p - 1$ を `Factors` (constexpr の因数分解) で分解し、素数べきの列を 2 つに分けて、それぞれの積を $A$、$B$ とします。$x$ の位数のうち、$A$ の側の素因数の部分は $x^B$ の位数、$B$ の側の部分は $x^A$ の位数に等しいので、素数べき 1 つになるまで分けて求め、最後に掛け合わせます。素数べき $q^e$ では、1 になるまで $q$ 乗を繰り返します。$x^A$ と $x^B$ は 2 乗の列を共有して一度に求めます。`primitive_root()` は位数 $p - 1$ の元を小さい方から探します。

前計算は $p - 1$ の因数分解で、1 回の問いの掛け算は $O(\log p \log\log p)$ 回です。素因数を 1 つずつ落とせるか試していた前の形に比べて、手元の Linux (gcc 15) で、$p = 998244353$ で 0.4 倍、$p - 1$ の素因数が 12 種類ある 14 桁の素数で 0.25 倍、$2^{64}$ に近い素数で 0.15 倍の時間になりました。$p - 1$ の因数分解が小さい素因数だけで済むなら、定数評価でも使えます。

`factors()` は $p - 1$ の素因数分解を `Factors` (`(素数, 指数)` の列) で返します。今の Library の `OrderFp::factors` (公開のメンバ) に当たる口で、`ArrayOnDivisors` に `ArrayOnDivisors<long long, long long> x(P - 1, ord.factors());` と渡すと、$P - 1$ の分解を 2 回せずに済みます。
