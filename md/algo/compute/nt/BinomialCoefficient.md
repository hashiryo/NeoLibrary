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

$m = \prod p^e$ と分け、素数べき $p^e$ ごとに Granville の方法で $C(n, r) \bmod p^e$ を求めて CRT で束ねます。$p$ を取り除いた階乗の表 `facts` と、$p$ 進の桁和の表 `ds` を持ち、$n$ を $pp = p^{e+k}$ で割りながら桁を見ます。$pp$ は `pre_size` 以下の最大の $p$ の冪 ($p^e$ の倍数) です。$p = 2$ のとき $pp$ と $q$ は 2 の冪なので、桁を取り出す割り算はシフトにします。テンプレートの定数で分岐するので、シフトの側では割り算の命令が出ません。

表の大きさは $p^e$ に比例します。法の上限 ($10^9$) だけを見ると、法が $10^9$ に近い素数のとき $pp = p^e$ が $10^9$ になり、表が 4 GB になります。そこでコンストラクタで $\sum p^e \le 10^6$ を確かめ、超えるときは assert で止めます。$m \le 10^6$ の法は、どれもこの条件を満たします。

法が素数 1 つのときは `pre_size` を $2^{20}$ に、それ以外は $2^{14}$ にします。前計算は素数べきの和 $\sum p^e$ に対して $O(\sum p^e)$ ほど、1 問は $O(\log_m n)$ です。$m = 1$ はすべて 0、$n < r$ も 0 です。

今の Library の `BinomialCoefficient` と同じ算法で、因数分解に `factorize_pairs`、逆元に `inv_mod` を使います。`yosupo-binomial-coefficient` ($T = 2 \times 10^5$、$n \le 10^{18}$、$m \le 10^6$) の手元の Apple M2 Max で、新しい実装は最大 1358 ms、今の Library は 1372 ms でした。

$p = 2$ のシフトは、手元の M2 Max の同じ問題で合計 25357 ms に対し、割り算のままの版が 25766 ms でした (差は 1 割に届かない)。CI の同じ回 (AMD EPYC 9V74) では、x64-gcc の合計が 1842 ms に対し割り算のままが 2092 ms、x64-clang が 1799 ms に対し 1990 ms で、1 割から 2 割速くなりました。書き比べの版は procon-judge の `_shared/nt/binomial_div.hpp` に置いています。

CI の x64-gcc (AMD EPYC 9V74) は 131 ms、11 MB で、x64-clang が 122 ms、arm (Neoverse-N2) は gcc が 156 ms、clang が 154 ms でした。今の Library の x64-gcc は 190 ms、11 MB (Intel Xeon 6975P-C) で、CPU モデルが違います。
