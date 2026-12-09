---
title: オンライン・オフライン変換 (DP の依存を分割統治で処理)
documentation_of: ../../neo/base/engine/query/online_offline_dp.hpp
---

`dp[j]` が手前の `dp[i]` ($i < j$) に依存する DP を、添字の分割統治で解きます。添字 $0$ から $n - 1$ までを半分に分け、左半分 `[l, m)` の dp が確定してから、$m$ をまたぐ寄与を `induce(l, m, r)` でまとめて処理し、そのあと右半分 `[m, r)` を解きます。

```cpp
template <class F> void online_offline_dp(int n, const F& induce);
```

`induce(l, m, r)` は、左半分 `[l, m)` の dp が確定した状態で呼ばれます。中では、左半分から右半分 `[m, r)` への寄与をまとめて処理します。全ての組 $i < j$ は、ちょうど 1 回の `induce` で処理されます。`induce` が書き換えてよいのは `dp[m..r)` だけで、`dp[..m)` には触らないようにします。

呼び出しは $n - 1$ 回で、順は中順 (左の部分木、`induce`、右の部分木) です。再帰はせず、明示的なスタックでたどります。スタックの深さは $O(\log n)$ です。

## 使い方 (Monge の min)

`dp[j] = min_{i < j} (dp[i] + w(i, j))` で、$w$ の行の最小の列が行について単調 (Monge) なときは、`induce` の中で [単調な行最小](../../../algo/optimize/monge/monotone_minima.md) を呼びます。右半分の各行について、左半分の列の中の最小を求めます。

```cpp
// dp[j] = min_{i < j} dp[i] + (S_j - S_i - L)^2
const long long INF = std::numeric_limits<long long>::max() / 4;
auto w = [&](int i, int j) { const long long d = s[j] - s[i] - L; return d * d; };
std::vector<long long> dp(n + 1, INF);
dp[0] = 0;
online_offline_dp(n + 1, [&](int l, int m, int r) {
  // 行 m + y、列 l + x。
  auto value = [&](int y, int x) { return dp[l + x] + w(l + x, m + y); };
  auto best = monotone_minima<long long>(r - m, m - l, value);
  for (int y = 0; y < r - m; ++y) {
    const int i = l + best[y];
    const long long v = dp[i] + w(i, m + y);
    if (v < dp[m + y]) dp[m + y] = v;
  }
});
```

この形は、[LARSCH](../../../algo/optimize/monge/larsch_dp.md) の `larsch_dp` のほうが速いです。$w$ の評価が `larsch_dp` は $O(n \log n)$ 回、こちらは $O(n \log^2 n)$ 回です。こちらを使うのは、下のように核が monotone minima でないときです。

## 使い方 (和の畳み込み)

`dp[j] = sum_{i < j} (dp[i] * g[j - i])` のように和を取る形では、`induce` の中で畳み込みを 1 回します。左半分の dp を $g$ と畳み込み、右半分の範囲の係数を足します。

```cpp
// dp[j] = sum_{i < j} dp[i] * g[j - i] (mod 998244353、g[0] = 0)
using Z = ZMod<998244353>;
std::vector<Z> dp(n + 1);
dp[0] = 1;
online_offline_dp(n + 1, [&](int l, int m, int r) {
  std::vector<Z> left(dp.begin() + l, dp.begin() + m);
  // 要るのは j - l <= r - l - 1 次の係数だけなので、g は r - l 項で足りる。
  std::vector<Z> gp(g.begin(), g.begin() + (r - l));
  auto c = convolve<Ntt>(left, gp);
  for (int j = m; j < r; ++j) dp[j] += c[j - l];
});
```

$j - l$ 次の係数が、左半分から $j$ への寄与の和です。この形は、[relaxed (オンライン) の畳み込み](../../core/poly/relaxed.md) のほうが速いことが多いです。係数ごとに 1 つずつ決められ、変換の作り置きも効くためです (和の畳み込み、n = 2 * 10^5 の乱択で、手元の Apple M2 Max はこの形が 105.7 ms、relaxed が 59.8 ms)。こちらを使うのは、畳み込み以外の核を渡すときです。

## 使うときの目安

- `dp[j] = min_{i < j} (dp[i] + w(i, j))` で $w$ が Monge なら [LARSCH](../../../algo/optimize/monge/larsch_dp.md) を使います。こちらの出番は、核が monotone minima でも Toeplitz の畳み込みでもないときです (問題ごとのバッチ処理など)。
- 和の畳み込みが Toeplitz ($g$ が位置によらない) なら [relaxed の畳み込み](../../core/poly/relaxed.md) を使います。
- 左半分の答えを右半分が読まない (cross どうしが独立な) 数え上げなら、[CDQ 分割統治](cdq.md) を使います。こちらは dp の確定順を守って `induce` を呼びます。
- `induce` 1 回の計算量が、節の幅 $s$ について $O(s \log s)$ なら、全体で $O(n \log^2 n)$ です。$O(s)$ なら $O(n \log n)$ です。

## 中身

1. 幅 $n$ の節から始め、節を真ん中で 2 つに分けます。
2. 左の子を先に解き、そのあと `induce(l, m, r)` を呼び、最後に右の子を解きます。
3. 幅 1 の節は何もしません。

節を積むのは明示的なスタックで、再帰の深さぶんのコールスタックは使いません。`induce` の呼び出しは $n - 1$ 回です。
