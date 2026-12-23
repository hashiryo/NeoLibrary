---
title: 2 平方和の分解
documentation_of: ../../neo/algo/compute/nt/two_squares.hpp
---

整数を 2 つの平方の和に分けます。

```cpp
std::optional<std::pair<unsigned long long, unsigned long long>> two_squares(unsigned long long n);
std::vector<std::pair<unsigned long long, unsigned long long>> two_squares_all(unsigned long long n);
```

`two_squares(n)` は、$n = a^2 + b^2$ かつ $0 \le a \le b$ を満たす $(a, b)$ を 1 組返します。分けられないときは `std::nullopt` です。$n = 0$ は $(0, 0)$、$n = 1$ は $(0, 1)$ になります。$n \le 10^{18}$ が前提で、それより大きい `n` は assert で止まります。

2 平方和で表せるのは、$p \equiv 3 \pmod 4$ の素因数がすべて偶数乗で入る $n$ だけです。返す組は 1 つに決まらないことがあり、どれを返すかは決めていません。

`two_squares_all(n)` は、$n = a^2 + b^2$ かつ $0 \le a \le b$ を満たす組を 1 回ずつ全部返します。順は決めていません。分けられないときは空の列です。順を区別した組 (たとえば $(3, 4)$ と $(4, 3)$ の両方) がほしいときは、$a \ne b$ の組を入れ替えて足します。

$n$ を素因数分解し、素数べきごとにガウス整数 $\mathbb{Z}[i]$ の積にまとめます。$p = 2$ は $1 + i$ のべき、$p \equiv 3 \pmod 4$ で指数が偶数なら実数の $p^{e/2}$、$p \equiv 1 \pmod 4$ は [sqrt_mod](../../../base/core/nt/sqrt_mod.md) で $-1$ の平方根を出して Cornacchia の方法で $p = x^2 + y^2$ に分け、$x + yi$ のべきを掛けます。積の実部と虚部の絶対値が答えです。

`two_squares_all` は、$p \equiv 1 \pmod 4$ の素数べき $p^e$ ごとに $(x + yi)^k (x - yi)^{e - k}$ ($k = 0, \ldots, e$) を作り、全部の組み合わせの積を作ります。単位 $\pm 1, \pm i$ を掛けて実部が正、虚部が 0 以上になるように寄せた積と、$a \ge 1, b \ge 0$ の組は 1 対 1 に対応するので、寄せたあと $a \le b$ のものだけを残せば、並べ替えも重複の除去も要りません ($n$ が平方数のときの $(0, \sqrt n)$ は $(\sqrt n, 0)$ から作ります)。

`two_squares` の計算量は素因数分解が支配的で、[factorize](factorize.md) と同じです。素数べきごとの手間は $O(\log^2 p)$ (平方根が累乗、Cornacchia が Euclid) で、ガウス整数の積は $O(\log n)$ 回です。メモリは素因数の列のほかは $O(1)$ です。部分積のノルムは $n$ を割り切るので、途中の値の絶対値は $\sqrt{n} \le 10^9$ に収まり、64 bit の符号つき整数で掛け算が溢れません。

`two_squares_all` は素因数分解に加えて、$p \equiv 1 \pmod 4$ の素数べきの指数を $e_1, \ldots, e_k$ として、$\prod (e_i + 1)$ に比例する手間とメモリがかかります。

```cpp
two_squares(5);   // {1, 2}
two_squares(45);  // {3, 6}
two_squares(7);   // std::nullopt (7 は 4^k (8m + 7) の形)
two_squares_all(25);  // {0, 5} と {3, 4}
```

$n = 0$ から $10^6$ までのすべて、$a^2 + b^2$ の形で作った乱択 300 組 ($n \le 10^{18}$)、$10^{18}$、$4^k (8m + 7)$ の列、$p \equiv 3 \pmod 4$ の大きい素数とその 4 倍で確かめています。
