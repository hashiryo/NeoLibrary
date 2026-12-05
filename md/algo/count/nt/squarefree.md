---
title: 無平方数の個数
documentation_of: ../../neo/algo/count/nt/squarefree.hpp
---

$n$ 以下の無平方数 (square-free integer、平方因子を持たない数) の個数を求めます。

```cpp
unsigned long long squarefree_count(unsigned long long n);  // 0 <= n <= 10^18
```

$$Q(n) = \sum_{d=1}^{\lfloor\sqrt n\rfloor} \mu(d) \left\lfloor \frac{n}{d^2} \right\rfloor$$

を使います。$\sqrt n$ は $10^{18}$ で $10^9$ になり $\mu$ をそこまで篩えないので、$D = \min(\sqrt n, 2 \times 10^7)$ で切ります。

**$d \le n^{1/3}$ の分:** $\mu(d)$ を 1 つずつ直に足します。$d$ がこの範囲では $\lfloor n/d^2 \rfloor$ が $d$ ごとに変わるので、区間にまとめずに足したほうが速くなります。

**$n^{1/3} < d \le D$ の分:** $\lfloor n/d^2 \rfloor$ が同じになる $d$ の区間 $(d, \lfloor\sqrt{n/v}\rfloor]$ をまとめて、$M$ の差で足します。区間の数は $O(n^{1/3})$ です。

**$d > D$ の分:** $v = \lfloor n/d^2 \rfloor$ ごとにまとめると、部分和分で

$$\sum_{d>D} \mu(d) \left\lfloor \frac{n}{d^2} \right\rfloor = \sum_{v=1}^{V} \left( M\left(\left\lfloor\sqrt{n/v}\right\rfloor\right) - M(D) \right), \qquad V = \left\lfloor \frac{n}{(D+1)^2} \right\rfloor$$

になります。$M(y)$ は $y \le D$ が篩の累積和で、$y > D$ は双曲線の方法

$$M(y) = 1 - \sum_{i=2}^{u} M\left(\left\lfloor y/i \right\rfloor\right) - \sum_{e \le t_1} \mu(e) \left\lfloor y/e \right\rfloor + u M(t_1), \qquad u = \lfloor\sqrt y\rfloor,\ t_1 = \lfloor y/(u+1)\rfloor$$

をメモしながら求めます。$y > D$ で必要になる値は $\lfloor\sqrt{n/v}\rfloor$ とその床の商だけで、数は少ない ($D = 2 \times 10^7$、$n = 10^{18}$ で 5000 個ほど) ので、開番地法の小さな表に入れます。$\lfloor y/i \rfloor$ は $(y + 0.5) \cdot (1/i)$ の floor で求め、割り算を避けます。$y < 2^{51}$ なら、丸めの誤差が $y/i$ の小数部分 (0 か $1/i$ 以上) を越えないので正確です。

$\mu$ の篩は線形篩 (Euler の篩) で、合成数の印はビット列に持ちます。手間は $O(D + n D^{-3/2} + n^{1/3})$ で、$n = 10^{18}$ で $D = 2 \times 10^7$ のとき、手元の M2 Max で 200 ms ほど、記憶は 105 MB ほどです。procon-judge の yosupo-counting-squarefrees の提出が使っています。

今の NeoLibrary の `mertens` は 1 つの $N$ の商の列 $\lfloor N/q\rfloor$ の上で $M$ を求める型で、$\lfloor\sqrt{n/v}\rfloor$ のような形の値は引けません ($N = 10^{18}$ では篩の上限が $\sqrt N = 10^9$ になり、場所も足りません)。$M$ の再帰と篩はこの関数の中に持っています。
