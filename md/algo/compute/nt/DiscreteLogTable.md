---
title: 法が固定の離散対数
documentation_of: ../../neo/algo/compute/nt/DiscreteLogTable.hpp
---

素数 $p$ と原始根 $g$ を固定して、$g^x \equiv a \pmod p$ となる $x$ を表で引きます。

```cpp
DiscreteLogTable D(p, g);  // 表を作る
long long x = D(a);        // 0 ≤ x < p - 1。a ≡ 0 なら -1
```

$2 \le p < 2^{30}$ の素数 `p` と、その原始根 `g` を受けます。範囲の外と、`g` が原始根でないときは assert で止めます。$p$ が素数であることは確かめません。`a` は $p$ 以上でもかまいません ($p$ で割った余りに直します)。1 つの $p$ について多くの $a$ を引くときに使います。表を作るのに 6〜9 ms かかり、引くのは 1 問 0.01 us ほどです (手元の M2)。問いが少ないなら [discrete_log](discrete_log.md) のほうが速く、境目は $p - 1$ のいちばん大きい素因数で変わります。$p = 998244353$ (最大の素因数が 17) では 1,300 問ほど、$p = 10^9 + 7$ (最大の素因数が 500000003) では 50 問ほどです。

maspy の 1 問 O(1) の方法です。$a \equiv num / den \pmod p$ で、$|num|$ が $L = \max(1.3 \cdot 10^6, p \cdot 13/10000 + 1)$ 以下、$den$ が $2^{16}$ 未満となる分数を表で引きます。分数の表は、$a / p$ を $10^6$ 等分した区画ごとに 1 つずつ持ちます。log の表を $|num|$ の上限まで前もって作っておき、1 問は表を 2 回引くだけで済ませます。log の表は、最初の 10 個の素数を Pohlig-Hellman で、$\sqrt{p}$ までの残りの素数を分数の表を使った歩みで求めます。$\sqrt{p}$ より大きい整数は、$p = (p / i) i + (p \bmod i)$ の関係で埋めます。$p < 2 \times 10^6$ なら $g$ の冪をたどって全部の log を表にします。

分数の表と log の表の作り方は `neo/base/core/nt/log_table.hpp` にあり、`FareyPow` (`farey_mod.hpp`) と共有します。分数の表の区画が埋まらないときは $L$ を 1.5 倍して埋め直し、歩みが 4096 歩を超えた素数は baby-step giant-step で解きます。

表は合わせて 9 MB ほどで、Linux では 2 MB 境界の mmap に置いて huge page を頼みます。procon-judge の yosupo-discrete-logarithm-fixed-mod は、$p \le 10^9$ で $10^6$ 問のケースです。表を作るのも含めて、x64 の CI のランナーで最大 20 ms ほどでした。
