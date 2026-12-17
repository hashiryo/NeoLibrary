---
title: Knuth の最適化 (区間 DP)
documentation_of: ../../neo/algo/optimize/monge/knuth_dp.hpp
---

区間 DP $dp[l][r] = \min_{l \le k < r} (dp[l][k] + dp[k+1][r]) + w(l, r)$、$dp[i][i] = 0$ を、$O(n^2)$ で解きます。

```cpp
template <class T, class F> T knuth_dp(int n, const F& w);
```

`w(l, r)` は区間の費用で、`T` を返します。返るのは `dp[0][n-1]` です。$n \le 1$ なら 0 を返します。

費用が次の 2 つを満たすときに使えます。

<!-- textlint-disable ja-technical-writing/max-comma -- 数式の引数の区切りを読点として数えるため -->
- quadrangle inequality: $w(a, c) + w(b, d) \le w(a, d) + w(b, c)$ ($a \le b \le c \le d$)
- 単調性: $a \le b \le c \le d$ なら $w(b, c) \le w(a, d)$
<!-- textlint-enable ja-technical-writing/max-comma -->

このとき最適な $k$ を $opt[l][r]$ とすると、$opt[l][r-1] \le opt[l][r] \le opt[l+1][r]$ が成り立ちます。各区間の $k$ をこの範囲に絞れるので、全体が $O(n^2)$ になります。`w` の呼び出しも $O(n^2)$ 回です。

dp は三角配列 ($n(n+1)/2$ 個) に置き、`opt` は直前の長さの層だけ持ちます。各欄は長さの層の順に書いてから読むので、確保では 0 で埋めず、対角だけ 0 を置きます。`T` が 8 byte なら $n = 5000$ で 100 MB です。

```cpp
std::vector<long long> pre(n + 1);  // pre[i] = 先頭 i 個の和
for(int i= 0; i < n; ++i) pre[i + 1]= pre[i] + a[i];
auto w= [&](int l, int r) { return pre[r + 1] - pre[l]; };
long long ans= knuth_dp<long long>(n, w);
```

費用が区間和なら quadrangle inequality が等号で成り立つので、この形で使えます。procon-judge の cses-2088 (Knuth Division、$n \le 5000$) では、計測区間の最大が 256.7 / 264.9 ms (x64-gcc / x64-clang) で、手書きの参照が 193.4 / 225.6 ms でした。差は費用の関数呼び出しと三角配列の添字の分と見ています。手元の M2 では $n = 5000$ が 0.13 s、$n = 3000$ が 0.04 s です。
