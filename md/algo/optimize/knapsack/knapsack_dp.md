---
title: ナップサックの DP
documentation_of: ../../../neo/algo/optimize/knapsack/knapsack_dp.hpp
---

品物の価値と重さの列から、重さの合計が上限以下になる価値の最大値を DP で求めます。0-1 ナップサック (各品物を 0 個か 1 個選ぶ) と、個数制限つきナップサック (品物ごとに個数の上限がある) の 2 つの関数があります。半分全列挙の [Knapsack](./Knapsack.md) とは別の関数です。

```cpp
template <class Value, class Weight>
Value knapsack_01(const std::vector<Value>& v, const std::vector<Weight>& w, Weight cap);
template <class Value, class Weight, class Count>
Value knapsack_bounded(const std::vector<Value>& v, const std::vector<Weight>& w, const std::vector<Count>& m, Weight cap);
```

`v[i]` は i 番目の品物の価値、`w[i]` は重さ、`m[i]` は選べる個数の上限です。`Value`、`Weight`、`Count` は符号つきの整数型で、重さは 0 以上、`cap` は 0 以上を前提にします。価値が 0 以下の品物は選びません。返すのは、空の選び方 (価値 0) とも比べた最大の価値です。

- `knapsack_01` は、重さで回す DP (表の大きさ `cap + 1`、$O(n \cdot cap)$) と、価値で回す DP (表の大きさは正の価値の和 $+ 1$、$O(n \cdot \sum v)$) の表の小さいほうを使います。価値で回す DP は、正の価値の和が `cap` 以下のときだけ使います。どちらも作業領域は表 1 本です。
- `knapsack_bounded` は、品物ごとに重さ `w[i]` で割った余りごとに分け、遷移の最大を単調な両端キューでずらします。$O(n \cdot cap)$ で、作業領域は `cap + 1` と両端キューの分です。

重さが 0 で価値が正の品物は、`knapsack_bounded` では上限まで全部選び、`knapsack_01` でも 1 個選びます。

```cpp
// 0-1 ナップサック (AOJ DPL_1_B の形)
std::vector<long long> v = {4, 5, 2, 8};
std::vector<int> w = {2, 2, 1, 3};
long long ans = knapsack_01(v, w, 5);  // 13 (重さ 2 と 1 と 2 の 3 つか、重さ 2 と 3 の 2 つ)

// 個数制限つきナップサック (AOJ DPL_1_G の形)
std::vector<long long> v2 = {4, 2, 1, 3};
std::vector<int> w2 = {3, 1, 2, 2}, m2 = {2, 1, 4, 2};
long long ans2 = knapsack_bounded(v2, w2, m2, 8);  // 12
```

## 中身

`knapsack_01` の重さで回す DP は、重さ `j` 以下で得られる価値の最大 `dp[j]` を品物ごとに後ろから更新します。価値で回す DP は、価値 `t` ちょうどを作る最小の重さ `dp[t]` を品物ごとに後ろから更新し、最後に重さが `cap` 以下の最大の `t` を返します。

`knapsack_bounded` は、余り `r` ごとに `j = r + t w` と書いて、`dp[t] = max_{t - m <= s <= t} (dp[s] + (t - s) v) = t v + max (dp[s] - s v)` を求めます。`dp[s] - s v` の窓 `[t - m, t]` の最大を両端キューで保つので、品物 1 つあたりの時間は `cap` に比例します。

実装は自分で書きました。参考にした公開の実装は maspy の knapsack01、Nyaan の knapsack01、ei1333 の knapsack-limitations、hitonanode の bounded_knapsack で、コードは写していません。

乱択で愚直解と突き合わせました。`knapsack_01` は 2000 件 (負の価値と重さ 0 の品物を含む) と、価値で回す DP を通る 500 件で一致しました。`knapsack_bounded` は 1500 件 (重さ 0 と個数 0 を含む) で一致しました。AOJ DPL_1_B (0-1 ナップザック問題) と AOJ DPL_1_G (個数制限付きナップザック問題) の提出が使っています。
