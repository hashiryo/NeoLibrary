---
title: 二項係数の前からの和 (状態を持って動かす)
documentation_of: ../../neo/algo/count/nt/binomial_prefix_sum.hpp
---

$S(n, k) = \sum_{i=0}^{k} \binom{n}{i}$ を法 $p$ で求める型です。状態 $(n, k, S)$ を持ち、$(n, k)$ が動くたびに 1 歩ずつ移すので、1 問あたり $O(|\Delta n| + |\Delta k|)$ で答えます。

```cpp
template <class Z> class BinomialPrefixSum {  // Z = ZMod<p>
 explicit BinomialPrefixSum(int max_n);  // 0 <= n <= max_n < p
 Z operator()(int n, int k);              // S(n, k)。0 <= k <= n (k > n は 2^n)
 Z pow2(int n) const;
};
```

移し方は次の 5 つです。

- $S(n+1, k) = 2 S(n, k) - \binom{n}{k}$
- $S(n, k+1) = S(n, k) + \binom{n}{k+1}$
- 斜め: $S(n+1, k+1) = 2 S(n, k) + \binom{n}{k+1}$
- $S(n-1, k) = (S(n, k) + \binom{n-1}{k}) / 2$
- $S(n, k-1) = S(n, k) - \binom{n}{k}$

$\binom{n}{k}$ は階乗の表 (`Factorial`) でひきます。$n$ と $k$ の両方が増えるときは斜めに動かします。$n$ を先に増やすと $k$ が $n$ を追い越すためです。

クエリの $k$ は $m = \min(k, n-k-1)$ に折って持ちます。$S(n, k) = 2^n - S(n, n-k-1)$ なので、折ると動く距離が半分になり、答えるときに $2^n$ から引きます。$k = n$ は $2^n$ をそのまま返します。状態は $(0, 0, 1)$ から始めます。

多数のクエリを処理するときは、呼ぶ側で $(n$ を $\mathit{max\_n}/\sqrt T$ ごとのブロックに切り、同じブロックの中は $k$ を昇順と降順の交互に$)$ 並べてから順に渡します。動く距離の合計が $O((\mathit{max\_n} + T)\sqrt{\mathit{max\_n}})$ ほどになります。この並べ方は `Mo` と同じ考え方です。

前計算は階乗の表と $2$ の冪で $O(\mathit{max\_n})$、記憶も $O(\mathit{max\_n})$ です。procon-judge の yosupo-prefix-sum-of-binomial-coefficient ($T \le 2 \times 10^5$、$0 \le K \le N \le 2 \times 10^5$) の提出が使っています。
