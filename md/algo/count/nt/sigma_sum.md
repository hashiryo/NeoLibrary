---
title: 約数の和の総和
documentation_of: ../../neo/algo/count/nt/sigma_sum.hpp
---

$n$ 以下の約数の和の総和

$$\Sigma\sigma(n) = \sum_{i=1}^{n} \sigma(i) = \sum_{x=1}^{n} x \left\lfloor \frac{n}{x} \right\rfloor$$

を求めます。

```cpp
unsigned __int128 sigma_sum(unsigned long long n);  // 0 <= n < 2^63
```

$\Sigma\sigma(n)$ は $xy \le n$ の格子点を重み $x$ で数えたものです。$O(n^{1/3} \log n)$ 時間、$O(n^{1/3})$ の場所で求めます。返り値は $n = 2^{63}-1$ で $6.99 \times 10^{37}$ になるので、unsigned __int128 で丸めずに返します。

**区間の分け方:** $x \le x_1 = \lfloor\sqrt n\rfloor$ と $x > x_1$ に分け、後者を $x$ と $y$ の入れ替えで前者の形に直すと

$$\Sigma\sigma(n) = x_1 T(x_1) + \sum_{x \le x_1,\ y > x_1,\ xy \le n} (x + y)$$

になります ($T$ は三角数)。$x \le x_0 = \lfloor(2n)^{1/3}\rfloor$ の部分は $\lfloor n/x\rfloor$ を 1 つずつ足し、$x_0 < x \le x_1$ の部分は格子点の凸包の辺ごとの台形でまとめて足します (Min_25 の S_1(n) の形)。

**台形の重みつきの和:** 台形 $(x, y) \to (x + dx, y - dy)$ の列 $x + i$ ($1 \le i \le dx$) の高さは $h_i = y - \lfloor i \cdot dy/dx\rfloor$ です。$F_0 = \sum \lfloor i\,dy/dx\rfloor$、$F_1 = \sum i \lfloor i\,dy/dx\rfloor$、$F_2 = \sum \lfloor i\,dy/dx\rfloor^2$ として、台形ごとに $H_x$ (x の重みの和) と $H_y$ ($\sum h_i(h_i-1)/2$) を足します。

$$H_x = \sum_i (x+i)h_i = y \left(dx \cdot x + \frac{dx(dx+1)}{2}\right) - x F_0 - F_1$$

$$H_y = \sum_i \frac{h_i(h_i-1)}{2} = \frac{dx\,y^2 - 2y F_0 + F_2 - dx\,y + F_0}{2}$$

最後に正方形の部分 $x_0 < x \le x_1$、$y \le x_1$ を引きます。

**中央値の統合式:** $F_0$、$F_1$、$F_2$ は、中央値 $m = u + v$ を作るときに、隣どうしの方向 $u = (a,c)$ (浅い方)、$v = (b,d)$ (深い方、$ad - bc = 1$) から $O(1)$ で出せます。

$$F_0(m) = F_0(u) + F_0(v) + bc$$

$$F_1(m) = F_1(u) + F_1(v) + a F_0(v) + c\left(\frac{b(b+1)}{2} + ab\right)$$

$$F_2(m) = F_2(u) + F_2(v) + 2c F_0(v) + c^2 b$$

$v = (0,1)$ のときは $u = (1,c)$ に限るので、$m = (1,c+1)$ の値を直に置きます。スタックに $(dx, dy)$ と $F_0$、$F_1$、$F_2$ の組を積むので、台形 1 つあたりの手間は $O(1)$ です。台形ごとに `FloorSumPower` を呼ぶ形は 1 台形あたり 3.8 µs かかり、この形の 300 倍遅いです ($n = 10^{18}$ の 1661 万個の台形に 57 秒)。

**凸包のたどり方:** `divisor_count_sum` と同じです。傾き $-dy/dx$ の区間を Stern–Brocot 木の中央値で狭め、中央値の傾きで進めるかを $xy \le n$ で判定し、進めなくなったら傾きがその点で曲線より上かで区間を捨てます。座標 $y$ と傾きの差 $dy$ は符号付きで持ちます。$y - dy$ が負になる場面があり、その点は曲線の内側として扱うためです。$x \cdot y$、$dx \cdot y$、$dx \cdot dy$ の比較と積は 128 bit で取ります。凸包をたどる部分は `divisor_count_sum` と分けて持っています。数を数える側は多くの問題が読むので、簡素に保つためです。

**確かめた値**

- $n \le 30000$ のすべてと $10^6$ で、$O(n)$ の総当たりと一致します。
- $10^8$、$10^{10}$、$10^{12}$ と乱択の 1000 個 ($n \le 10^{12}$) で、$O(\sqrt n)$ と一致します。
- $\Sigma\sigma(10^{18}) = 822467033424113219363487627735401433$、$\Sigma\sigma(2^{63}-1) = 69967757211999963330866351805444477400$ で、$2^{63}-1$ は $O(\sqrt n)$ とも一致します。
- ASan と UBSan でも、$n \le 30000$ の総当たりがエラーなしで通ります。

手元の M2 Max で、$n = 10^{18}$ が 0.21 秒、$n = 2^{63}-1$ が 0.47 秒です。台形 1 つあたり 13 ns ほどです。

**`divisor_count_sum` との使い分け:** どちらも同じ凸包で $xy \le n$ の格子点をたどりますが、`divisor_count_sum` は点の数、こちらは重み $x$ の和を出します。点の数だけが要るときは `divisor_count_sum` を使ってください。
