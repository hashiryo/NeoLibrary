---
title: 時間 (添字) の分割統治 (CDQ)
documentation_of: ../../neo/base/engine/query/cdq.hpp
---

添字 $0, \ldots, n-1$ の列を半分に分けます。左半分 `[l, m)` が右半分 `[m, r)` に与える寄与を `cross(l, m, r)` で処理します。外側の分け方だけを持つ枠組みで、内側 (並べ方と、足す構造) は `cross` に書きます。再帰はせず、根に近い段の節から順に回します。

```cpp
template <class Cross>
void cdq(int n, const Cross& cross);     // [0, n)
template <class Cross>
void cdq(int l, int r, const Cross& cross);  // [l, r)
```

`cross(l, m, r)` は幅 2 以上の節ごとに 1 回ずつ、根に近い段から順に (深さの昇順で) 呼ばれます。同じ段の節どうしでは左が先です (段の中では幅がそろわないことがあります)。$n$ 要素の列では、`cross` の呼び出しは高々 $n - 1$ 回です。

`cross` は、自分が足したものを自分で戻し、ほかの呼び出しと状態を共有しません。そうすれば、節ごとの寄与は呼ぶ順によらず独立に足せます。一方で、左半分の答えを右半分が読む形 (分割統治で DP を進める形) には使えません。

```cpp
// 3 次元の半順序。点と問いを x で並べ、左半分の点が右半分の問いに効く分を数える。
// 同じ x では点を問いより先に置く。cross は、y で並べて z の Fenwick に足しては戻す。
struct Ev { int x, y, z, kind, id; };  // kind 0: 点、kind 1: 問い
std::vector<Ev> ev;                    // x で並べてある
Fenwick<monoid::Sum<int>> fw(zs.size());
auto cross = [&](int l, int m, int r) {
  std::vector<int> left, right;
  for (int i = l; i < m; ++i)
    if (ev[i].kind == 0) left.push_back(i);
  for (int i = m; i < r; ++i)
    if (ev[i].kind == 1) right.push_back(i);
  std::sort(left.begin(), left.end(), [&](int a, int b) { return ev[a].y < ev[b].y; });
  std::sort(right.begin(), right.end(), [&](int a, int b) { return ev[a].y < ev[b].y; });
  int k = 0;
  for (int j : right) {
    while (k < (int)left.size() && ev[left[k]].y <= ev[j].y) fw.add(rank_z(ev[left[k]].z), 1), ++k;
    ans[ev[j].id] += fw.prod(upper_bound(z, ev[j].z));
  }
  for (int t = 0; t < k; ++t) fw.add(rank_z(ev[left[t]].z), -1);
};
cdq((int)ev.size(), cross);
```

3 次元の半順序では、半分ごとに 2 つ目の座標で並べ替えるので、全体で $O(n \log^2 n)$ です。並べ替えを節ごとにせずに済ませたいときは、`cross` の外で列を 2 つ目の座標で並べておく形 (マージソートの要領) が考えられますが、この枠組みは節の列を渡さないので、並べ方は `cross` の中で決めます。

## 中身

1. 幅 $n$ の節から始め、各節を真ん中で 2 つに分けます。
2. 分けたら、その節の `cross(l, m, r)` を 1 回呼びます。
3. 幅 2 以上の子を次の段に積み、幅 1 になった節は落とします。段が空になったら終わりです。

節を積むのは段ごとの配列で、再帰の深さぶんのスタックは使いません。深さは $\lceil \log_2 n \rceil$ 段です。

## 使うときの目安

- 列の組 $(i, j)$ ($i < j$) を、半分をまたぐ組に 1 回ずつ分けて数える形に使います。3 次元の半順序、転倒数、時間の順の更新と問いの組などが載ります。
- 左半分の答えを右半分が読む形 (dp[j] が dp[i] に依存する形) には使えません。その形は [オンライン・オフライン変換](online_offline_dp.md) を使います。
- 要素に寿命 (足す時刻と消す時刻) があるなら [時間の上のセグ木](offline_lifetimes.md) のほうが向いています。寿命つきの要素を節に配るので、組を数える必要がありません。
- 区間クエリを端点の移動で処理する [Mo's algorithm](Mo.md) とも別で、こちらは添字の組の寄与を足します。
