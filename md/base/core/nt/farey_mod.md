---
title: Farey 分解による O(1) の逆元と冪
documentation_of: ../../neo/base/core/nt/farey_mod.hpp
---

素数 $p$ ($< 2^{30}$) を固定して、前計算のあと逆元と冪を $O(1)$ で返す maspy の方法の部品です。`ZMod` の `inv` と `pow` の口は変えず、前計算を持つ別の型として置いています。

```cpp
class FareyInverse {
 explicit FareyInverse(unsigned p);  // 前計算
 unsigned inv(unsigned x) const;     // 1 <= x < p
};
class FareyPow {
 explicit FareyPow(unsigned p);              // 前計算。原始根は内部で求める
 FareyPow(unsigned p, unsigned g);           // 前計算。原始根 g を渡す (g = 0 なら内部で求める)
 unsigned pow(unsigned a, unsigned long long e) const;  // 0 <= a < p、e は 64 bit
};
```

`FareyPow` は、原始根 `g` を渡す形も受けます。渡すと、$p - 1$ の素因数分解と原始根の探索を省けます。渡した `g` が原始根であることは、$p - 1$ の各素因数 $q$ について $g^{(p-1)/q} \ne 1$ を確かめます (assert)。$p = 998244353$ と 30 bit の素数 7 本では、前計算はどちらの形でも 6 ms ほどで、差は 1% でした (手元の Apple M2 Max)。これらの素数の原始根の探索はもともと安いためです。

$2 \le p < 2^{30}$ の素数 `p` を受けます。`p` が素数であることは確かめません。$p = 2$ も受ける。$x = 0$ の逆元はありません (assert で止まります)。

逆元は、$x \equiv num / den \pmod p$ で $|num| \le L$、$den < 2^{16}$ となる分数を、$x / p$ を $10^6$ 個に区切った Farey の表から $O(1)$ で引き、$x^{-1} = den \cdot num^{-1}$ とします。$|num| \le L$ の逆元は先に線形の漸化式で作っておきます。$L$ は $\max(32768,\ p / 1000)$ で、$p = 998244353$ では $998244$、$p$ が $2^{30}$ に近いと $1.07 \cdot 10^6$ です。表を埋めたあとに空きの区画が無いかを確かめ、空きがあれば $L$ を 1.5 倍して埋め直します ($2 \cdot 10^6$ から $2^{30}$ までの素数 400 本では 1 回で埋まりました)。

冪は、原始根 $g$ を求め、$g^x \equiv a \pmod p$ となる $x$ の表 ($1 \le a \le L$) を作って $a^e = g^{e \log a}$ とします。log の表は、最初の 10 個の素数を Pohlig–Hellman と BSGS で、$\sqrt p$ までの残りの素数を Farey の表を使った歩み ($q \cdot c^{-t}$ の分子と分母の log が分かるまで $t$ を進める) で、$\sqrt p$ までの合成数を最小の素因数から、$\sqrt p$ より大きい $i$ を $p = q i + r$ ($r = p \bmod i$、$q = \lfloor p / i \rfloor$) の関係で埋めます。$e \log a$ は法 $p - 1$ で取り、$g^x$ は $2^{15}$ ずつの 2 段の表で引きます。

1 問の道に割り算はありません。Farey の区画の番号は $\lfloor 2^{64} \cdot 10^6 / p \rfloor$ を掛けた上位 64 bit、指数と log の積の法 $p - 1$ は $\lfloor 2^{64} / (p - 1) \rfloor$ を掛けた上位、冪の表の積は Montgomery の掛け算 1 回で取ります。

前計算の時間と記憶 ($p = 998244353$、手元の Apple M2 Max で 1 本ずつ測った値):

- `FareyInverse`: 構築 6.9 ms、$10^6$ 問 5.4 ms。表は 4 MB の Farey と 4 MB の逆元。
- `FareyPow`: 構築 7.3 ms、$10^6$ 問 11.5 ms。表は 4 MB の Farey、4 MB の log、256 KB の冪の表。

$p$ が $2 \cdot 10^6$ 未満のときは、$g$ の冪をたどって全部の log と逆元を表にします (前計算 $O(p)$)。

log の表と Farey の表の作り方は `neo/base/core/nt/log_table.hpp` にあり、`DiscreteLogTable` (`neo/algo/compute/nt/`) と共有します。以前は base から algo を読めないため、`DiscreteLogTable` の中をこの部品に写していました。

procon-judge の self-mod-inv-prime と self-modpow-test-runtime-30 に lib-neo-o1 を足して、同じ問題の maspy の方法の写し (maspy_o1_plantard_tight、maspy_o1_index_calculus) と比べられるようにしました。`ZMod<0>` に法を入れて使う `ZMod` の `inv` と `pow` とは、小さい法は全部の値、大きい法は乱択で一致することを手元で確かめました (法 2 から 300 までの素数、1000003、2000003、998244353、$2^{30}$ に近い素数、乱択の 30 bit 素数。ASan と UBSan の回を含む)。

前計算を払うので、数問だけのときは `ZMod` の `inv` と `pow` より遅いです。1 つの法に多くの問があるときに使います。
