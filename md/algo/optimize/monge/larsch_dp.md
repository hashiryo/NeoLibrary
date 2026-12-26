---
title: LARSCH (オンラインの行最小)
documentation_of: ../../neo/algo/optimize/monge/larsch_dp.hpp
---

`dp[i] = min_{j < i} (dp[j] + w(i, j))` を、w が Monge (行の最小の列が行について単調) のときに解きます。`dp[0] = 0` で、返すのは `dp[0..n]` です。w の評価は O(n log n) 回です。

```cpp
template <class T, class F> std::vector<T> larsch_dp(int n, const F& w);
```

`w(i, j)` は `j < i` でだけ呼ばれます。dp の行を確定させる順を分割統治で決めます。行 m の最良の列は、行 l と行 r の最良の列の間に絞れるので、先に m を確定させ、[l, m] を解いてから、r を [l+1, m] で引き直し、[m, r] を解きます。

## 使い方

```cpp
// dp[i] = min_{j < i} dp[j] + (S_i - S_j)^2 (S は広義単調増加)
auto w = [&](int i, int j) {
  const long long d = s[i] - s[j];
  return d * d;
};
std::vector<long long> dp = larsch_dp<long long>(n, w);
```

行を 1 つずつ確定させるので、w が dp[j] を使う形でも解けます。行 i の dp を全部の j について引く [分割統治](../../../base/core/util/monotone_minima.md) は、行の順に dp が決まっている必要があります。

値の型は、足し算と比べ算ができて `std::numeric_limits<T>::max()` があれば何でも使えます。(値, 選んだ数) の組を渡すときは、その型の `std::numeric_limits` を書きます。

## 区間の長さに制限があるとき

選べる区間の長さ i - j に下限や上限があるときは、選べない所の w に大きい値を返します。下限と上限で、使える書き方が違います。

- **下限だけ (i - j >= L):** 短すぎる区間に、一律の大きい値を返してかまいません。
- **上限 (i - j <= R):** 一律の大きい値では、誤った答えになることがあります。超えた長さに比例する値 `BIG * (i - j - R)` を足してください。長さについて凸な関数を足すことになるので、w は Monge のままです。

`BIG` は、正しい答えの幅より大きく、`2 * BIG * n` が `T` に収まる値にします。

## 使い分け

- `dp[i] = min_{j < i} (dp[j] + w(i, j))` で w が Monge なら、まずこれを使います。
- [monge_shortest_paths](monge_shortest_paths.md) は同じ DP を O(n) 回の評価で解き、直前の頂点も返します。評価の回数は半分ほどに減りますが、1 回あたりの手間が重く、w が軽いうちはこちらのほうが速いです。CI の x64-gcc では、w が配列を数回読むだけの yukicoder 409 と 703〜705 で、こちらが 1.1〜2.0 倍速く出ました。w が重く、値が (距離, 個数) の組になる ABC355 G では、向こうが 1.6 倍速いです (clang では 1.1 倍)。向こうは、短すぎる区間に一律の大きい値を返す書き方では誤ることがあります。
- 同じ形を [オンライン・オフライン変換](../../../base/engine/query/online_offline_dp.md) で解くと、w の評価が O(n log^2 n) 回になります。min でない形 (和の畳み込みなど) は LARSCH では解けません。
- 和の畳み込み `dp[i] = sum_{j < i} dp[j] * g[i - j]` は [relaxed (オンライン) の畳み込み](../../../base/core/poly/relaxed.md) を使います。

## 中身

今の Library の simplified_larsch_dp を写したものです。procon-judge の yukicoder 409、703〜705、AOJ 3086、2603 で書き比べた記録は、algo-notes の notes/dp-optimization.md にあります。
