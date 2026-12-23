---
title: 二項係数 (合成数の法)
documentation_of: ../../neo/algo/compute/nt/BinomialCoefficient.hpp
---

法 $m$ ($1 \le m \le 10^9$、合成数でもよい) の二項係数を返します。$m$ が大きい素数に近いときは表が大きくなるので、素数べきの和 $\sum p^e$ が $10^6$ 以下であることも確かめます。

```cpp
class BinomialCoefficient {
 explicit BinomialCoefficient(int m, std::size_t pre_size = 1 << 14);
 int nCr(long long n, long long r) const;  // 0 <= n <= 1e18、0 <= r
 int nHr(long long n, long long r) const;
};
```

$m = \prod p^e$ と分け、素数べき $p^e$ ごとに Granville の方法で $C(n, r) \bmod p^e$ を求めて CRT で束ねます。$p$ を取り除いた階乗の表 `facts` とその逆数の表 `ifacts`、$p$ 進の桁和の表 `ds` を持ち、$n$ を $pp = p^{e+k}$ で割りながら桁を見ます。$pp$ は `pre_size` 以下の最大の $p$ の冪 ($p^e$ の倍数) です。

1 問の中には、割り算の命令も逆元の計算もありません。

- 桁を取り出す割り算は、前計算した掛け算とシフトにします ($p = 2$ はシフトだけ)。
- 分母は `ifacts` を掛けます。
- 繰り上がりの数を先に数え、$v_p(C(n, r)) \ge e$ と分かった時点で 0 を返します。$p = 2$ の繰り上がりの数は、popcount の差で桁を見る前に決まります。
- $pp$ が 1 桁分の大きい素数では、桁和は桁そのものなので `ds` を作りません。

表の大きさは $p^e$ に比例します。法の上限 ($10^9$) だけを見ると、法が $10^9$ に近い素数のとき $pp = p^e$ が $10^9$ になり、表が 4 GB になります。そこでコンストラクタで $\sum p^e \le 10^6$ を確かめ、超えるときは assert で止めます。$m \le 10^6$ の法は、どれもこの条件を満たします。

法が素数 1 つのときは `pre_size` を $2^{20}$ に、それ以外は $2^{14}$ にします。前計算は素数べきの和 $\sum p^e$ に対して $O(\sum p^e)$ ほど、1 問は $O(\log_m n)$ です。$m = 1$ はすべて 0、$n < r$ も 0 です。

今の Library の `BinomialCoefficient` と同じ算法で、因数分解に `factorize_pairs`、逆元 (前計算の 1 回) に `inv_mod` を使います。

`yosupo-binomial-coefficient` の全 30 入力を手元の Apple M2 Max (ほかの処理の負荷あり) で動かすと、CPU 時間の最大は 128 ms から 72 ms に、合計は 1652 ms から 956 ms になりました。比べた相手は、割り算の命令と問いごとの逆元を使い、途中で打ち切らない版です。$p = 2$ の割り算をシフトにするだけの効果は、procon-judge の `_shared/nt/binomial_div.hpp` で測ってあり、CI の x64 で 1 割から 2 割でした。
