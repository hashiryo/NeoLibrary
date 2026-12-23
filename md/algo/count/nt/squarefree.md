---
title: 無平方数の個数
documentation_of: ../../neo/algo/count/nt/squarefree.hpp
---

$n$ 以下の無平方数 (square-free integer、平方因子を持たない数) の個数を求めます。

```cpp
unsigned long long squarefree_count(unsigned long long n);  // 0 <= n <= 10^18
std::vector<unsigned long long> squarefree_count(const std::vector<unsigned long long>& ns);
```

1 つ目の口は 1 つの $n$ を受けます。2 つ目の口は問いの列をまとめて受け、`squarefree_count(n)` と同じ値を `ns` の順に返します。2 つ目の口は素数の表を 1 回だけ作ります。

```cpp
// 問いの列をまとめて受ける
std::vector<unsigned long long> qs = squarefree_count(std::vector<unsigned long long>{1000, 100000000000000ull});
// qs = {608, 60792710185947}
```

## 仕組み

$$Q(n) = \sum_{d=1}^{\lfloor\sqrt n\rfloor} \mu(d) \left\lfloor \frac{n}{d^2} \right\rfloor$$

この和の $d$ を、$2310 = 2 \cdot 3 \cdot 5 \cdot 7 \cdot 11$ と互いに素な数に限ります。2 から 11 までの素数の分は、$x$ 以下で、それらの平方のどれでも割れない数の個数 $C(x)$ にまとまります。

$$Q(n) = \sum_{b \perp 2310} \mu(b)\, C\left(\left\lfloor n / b^2 \right\rfloor\right)$$

$b$ を $c$ (約 $0.09 n^{0.4}$) で分けます。

- $b \le c$：直に足します。
- $b > c$：$w = \lfloor n / b^2 \rfloor$ ごとにまとめます。$w \le n / (c+1)^2$ のうち、2 から 11 までの素数の平方で割れないものについて、$\mu$ の和 $M'(y) = \sum_{b \le y,\, b \perp 2310} \mu(b)$ の差を足します。

$M'(\lfloor\sqrt{n/w}\rfloor)$ の求め方は、$y = \lfloor\sqrt{n/w}\rfloor$ の大きさで 3 つに分かれます。

1. $y \le c$：小さい方の累積和を引きます。
2. $c < y \le 13 c$：$x \le 13 c$ の $\mu(x)$ を $\lfloor n / x^2 \rfloor$ の箱に足し、後ろから累積します。
3. それより大きい：$E(x)$ を $x$ 以下の 2310 と互いに素な数の個数とすると、次の式 ($s = \lfloor\sqrt y\rfloor$) で、$w$ の大きい方から順に求まります。

$$M'(y) = 1 - \sum_{2 \le j \le s} M'\left(\left\lfloor y/j \right\rfloor\right) - \sum_{d \le s} \mu(d)\, E\left(\left\lfloor y/d \right\rfloor\right) + M'(s)\, E(s)$$

$\mu$ は篩の配列を作らず、13 以上の素数の積を小さい順にたどって数えます。箱に足すのは $\mu + 1$ で、$\mu = -1$ の数は何もしなくて済みます。だから、最後の素数を掛ける所の半分ほどが省けます。

## 速さと記憶

手間は $O(n^{2/5})$ ほどです。手元 (M2) で、$n = 10^{18}$ に 17 ms、$n = 10^{14}$ の 100 問に 63 ms、記憶は $10^{18}$ で 10 MB ほどでした (2026-12-23)。前は $\mu$ を $2 \times 10^7$ まで篩っていて、$10^{18}$ に 290 ms、105 MB かかっていました。

procon-judge の yosupo-counting-squarefrees の提出が 1 つ目の口を、spoj-SQFREE の lib-neo-batch が 2 つ目の口を使っています。考え方は、Library Checker の速い提出 (425045) の分け方を参考にしました。
