---
title: 二項係数の前からの和
documentation_of: ../../neo/algo/count/nt/binomial_prefix_sum.hpp
---

$S(n, k) = \sum_{i=0}^{k} \binom{n}{i}$ を法 $p$ で求める型です。1 問あたり $O(\sqrt{\mathit{max\_n}})$ で、クエリの順は問いません。

```cpp
template <class Z> class BinomialPrefixSum {  // Z = ZMod<p>
 explicit BinomialPrefixSum(int max_n);  // 0 <= n <= max_n < p で、p は奇数の素数
 Z operator()(int n, int k) const;        // S(n, k)。k >= n なら 2^n、k < 0 なら 0
 Z pow2(int n) const;
};
```

`Z` の法は実行時に決めるもの (`ZMod<0>`) でもかまいません。

## 中身

$n$ と $k$ が幅 $B = \sqrt{\mathit{max\_n}}$ の格子の点での値を持ち、いちばん近い格子点 $(n_0, k_0)$ から $(n, k)$ まで、内積 2 回で動きます。

- $k$ の向き: $S(n, k) - S(n, k_0) = n! \sum_{k_0 < i \le k} \frac{1}{i!} \cdot \frac{1}{(n-i)!}$
- $n$ の向き: $\dfrac{S(n, k_0)}{2^n} - \dfrac{S(n_0, k_0)}{2^{n_0}} = -\dfrac{1}{k_0!} \sum_{n_0 \le j < n} \dfrac{j!}{2^{j+1}} \cdot \dfrac{1}{(j-k_0)!}$

2 つ目は、$S(j+1, k) = 2 S(j, k) - \binom{j}{k}$ を $2^{j+1}$ で割って足し合わせたものです。どちらも長さは $B/2$ 以下です。1 歩ずつ動かすのに比べて歩数は減りませんが、和の途中で剰余を取らずに済むので、8 個ずつベクトルで回ります。

$S(n, k) = 2^n - S(n, n-k-1)$ なので、$k$ は小さい方の半分に折ってから求めます。$k$ が 0 に近ければ 0 から足し、真ん中に近ければ真ん中の値から引きます。真ん中の値は、$n$ が奇数なら $2^{n-1}$、偶数なら $\left(2^n - \binom{n}{n/2}\right) / 2$ です。

格子の行 ($n_0$ が同じ点) は、最初に使うときに $O(n_0)$ で作ります。前計算は階乗の表と $2$ の冪の $O(\mathit{max\_n})$ だけなので、クエリが少ないときは行を少ししか作りません。記憶は $O(\mathit{max\_n})$ です。

出典: 格子と内積の作りは、Library Checker の prefix_sum_of_binomial_coefficient の提出 413328 (sounansya) にならいました。

procon-judge の yosupo-prefix-sum-of-binomial-coefficient ($T \le 2 \times 10^5$、$0 \le K \le N \le 2 \times 10^5$) で測っています。手元 (M2) の乱択 ($N$ も $T$ も $2 \times 10^5$) では、クエリを並べ替えて 1 歩ずつ動かす前の形の 340 ms が 32 ms になりました。
