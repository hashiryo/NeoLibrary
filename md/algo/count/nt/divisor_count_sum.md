---
title: 約数関数の和
documentation_of: ../../neo/algo/count/nt/divisor_count_sum.hpp
---

$n$ 以下の約数関数の和

$$D(n) = \sum_{k=1}^{n} d(k) = \sum_{k=1}^{n} \left\lfloor \frac{n}{k} \right\rfloor$$

を求めます。

```cpp
unsigned __int128 divisor_count_sum(unsigned long long n);  // 0 <= n < 2^63
```

$D(n)$ は双曲線 $xy \le n$ の下の格子点の数です。双曲線の対称性を使うと $O(\sqrt n)$ になり、$x \le \lfloor\sqrt n\rfloor$ の格子点の数 $L$ から $D(n) = 2L - \lfloor\sqrt n\rfloor^2$ で出せます。この関数は、$L$ を格子点の凸包の辺ごとの台形で数えて $O(n^{1/3} \log n)$ にします。

**区間の分け方:** $x \le x_0 = \lfloor(2n)^{1/3}\rfloor$ の部分は $\lfloor n/x\rfloor$ を 1 つずつ足します。$x_0$ より右では $f''(x) = 2n/x^3 \le 1$ で曲線の曲がりが緩いので、凸包の辺が長くなり、辺の下の台形をまとめて数えられます。

**凸包のたどり方:** 傾き $-dy/dx$ の区間を、Stern–Brocot 木の中央値 $(dx_1 + dx_2,\, dy_1 + dy_2)$ で狭めます。中央値の傾きで進めるかを `inside(x, y)` ($xy \le n$) で判定し、進めなくなったら `prune` (傾きがその点で曲線より上か) で区間を捨てます。頂点の数は $O(n^{1/3} \log n)$ です。

- 座標 $y$ と傾きの差 $dy$ は符号付きで持ちます。$y - dy$ が負になる場面があり、その点は曲線の内側として扱います。u64 で持つと回り込んで内側のループが止まりません。
- $x \cdot y$ と $dx \cdot y$ の比較は 128 bit で取ります。$x \le \sqrt n$、$y \le 2n^{2/3}$ で、積は $2n$ に近づきます。
- $\lfloor\sqrt n\rfloor$ と $\lfloor(2n)^{1/3}\rfloor$ は、double で見積もった値を整数の 2 乗と 3 乗で直して出します。`kth_root` と同じ形の 10 行ほどの写しをヘッダに持っています。この 2 つだけのために `kth_root.hpp` を読むと閉包が 3.6 KB 増えるためです。

**確かめた値**

- $n \le 3000$ のすべてと $10^4$・$10^5$・$10^6$ で、$O(n)$ の愚直と一致します。
- $10^9$ と $10^{12}$ で、$O(\sqrt n)$ と一致します。
- $10^{15}$・$10^{17}$・$10^{18}$・$2^{63}-1$ で、2 つの方法が一致した既知の値と一致します。
- $N \le 10^{10}$ で、`DirichletSeries` の `get_d(N).sum()` と一致します。

手元の M2 Max で、$n = 10^{18}$ が 0.11 秒、$n = 2^{63}-1$ (答え 404193099932803760669) が 0.24 秒です。$O(\sqrt n)$ は同じ環境で 0.87 秒と 2.59 秒でした。

**`DirichletSeries` の `get_d` との使い分け:** 単独の $n$ 1 つを速く出したいときはこちらを使ってください。`get_d(N)` は $N < 2^{53}$ で $\Theta(N^{2/3} \log^{1/3} N)$ と重く、場所も $N = 10^{12}$ で 100 MB を超えます。逆に、$\lfloor N/q \rfloor$ の上の累積和 $D(\lfloor N/q \rfloor)$ がすべて要る (ほかの級数との積や商を作る) ときは `DirichletSeries` の型を使ってください。こちらは 1 つの $n$ に閉じていて、ほかの $n$ の値を引けません。

同じ凸包のたどり方を使い、格子点を重み $x$ で数える $\Sigma\sigma(n) = \sum_{i \le n} \sigma(i)$ の [sigma_sum](sigma_sum.md) もあります ($n < 2^{63}$、$O(n^{1/3} \log n)$)。点の数だけが要るときは、重みを持たないこちらの関数のほうが簡素です。
