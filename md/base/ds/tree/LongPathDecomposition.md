---
title: 長さ優先の分解
documentation_of: ../../neo/base/ds/tree/LongPathDecomposition.hpp
---

骨格 [Tree](Tree.md) を受けて、各頂点の高さ、長い子 (高さが最大の子)、道の頭、深さを添字にした DP を道ごとに共有するための位置を出す分解です。長い子の位置を親の位置 + 1 にするので、道の上の DP の値は 1 本の配列の連続した区間に並びます。

```cpp
class LongPathDecomposition;
explicit LongPathDecomposition(const Tree& t);  // 森もよい。t はこの型より長く生きていること
void build(const Tree& t);
int height(int v) const;        // v の部分木の高さ (v から下への最長の辺の数)
int long_child(int v) const;    // 高さが最大の子 (無ければ -1)
int head(int v) const;          // v を含む道の頭
int index(int v) const;         // 共有配列での v の位置
int chain_length(int h) const;  // 道 h の長さ
int size() const;               // 頂点の数
int array_size() const;         // 共有配列の大きさ (= size())
template <class F> void merge_children(int v, const F& f) const;
```

| メンバ | 中身 |
| --- | --- |
| `height(v)` | `v` の部分木の高さ。葉は 0 |
| `long_child(v)` | 高さが最大の子。同じ高さの子が複数あるときは位置の小さい方。子が無ければ −1 |
| `head(v)` | `v` を含む道の頭 (道の上で一番上の頂点) |
| `index(v)` | 共有配列での `v` の位置。長い子は親の `index` + 1 |
| `chain_length(h)` | 道 `h` の長さ。道の区間は `[index(h), index(h) + chain_length(h))` |
| `array_size()` | 共有配列の大きさ。頂点の数に等しい |

長い子をたどってできる道が頂点を分け、道ごとに共有配列の区間が 1 つ決まります。区間は道ごとに重ならず、全部を合わせると `[0, N)` になります。長い子は親の区間を 1 つずらして使うので、道の上では深さがそのまま区間の位置になります。

## 使い方

深さで添字を付ける DP は、位置の逆順 (子が親より先) に頂点を回し、共有配列に書きます。CF 1009F (各頂点の部分木で、最も多い深さのうち最小のもの) の例です。

```cpp
Tree t(n, es);
LongPathDecomposition lp(t);
std::vector<int> dp(lp.array_size());
std::vector<int> ans(n);
for (int i = n; i-- > 0;) {
  const int v = t.to_vertex(i);
  const int base = lp.index(v), lc = lp.long_child(v);
  dp[base] = 1;
  // 長い子の答えを 1 つずらした所から始める。
  int best = lc >= 0 ? ans[lc] + 1 : 0;
  lp.merge_children(v, [&](int dst, int src, int len) {
    for (int j = 0; j < len; ++j) {
      dp[dst + j] += dp[src + j];
      const int d = dst + j - base;
      if (dp[base + d] > dp[base + best] || (dp[base + d] == dp[base + best] && d < best)) best = d;
    }
  });
  // 最大の数が 1 なら、深さ 0 (自分だけ) と同じ数なので浅い方を取る。
  if (dp[base + best] == 1) best = 0;
  ans[v] = best;
}
```

`dp[base + d]` は `v` から `d` 下の頂点の数で、答えは `dp` が最大になる最小の `d` です。答えは頂点ごとに幅を走査せず、併合で値を足すたびに `(数, 深さ)` の最大を直して出します。幅を毎回走査すると、道で $O(N^2)$ になります。

## 共有配列

共有配列は 0 で埋める必要がありません。どの要素も、その頂点を回すときに 1 で書いてから、長い子でない子の併合で足されます。`v` を回すときには、長い子の値が `index(v) + 1` から並んでいます。

`merge_children(v, f)` は、`v` の長い子でない子 `c` について `f(dst, src, len)` を呼びます。`dst` は `index(v) + 1`、`src` は `index(c)`、`len` は `height(c) + 1` です。`c` は道の頭なので、`src` から `len` 個が `c` の道の区間です。`dst` 側の区間は、`v` の道の終わりまでの内側に収まります。子は位置の順に呼びます。

## 森

骨格と同じく森を受けます。木ごとに道と区間を決めるので、成分ごとの DP が同じ配列の別の区間で回ります。

## 中身

位置の逆順に、高さを子から親へ 1 ずつ伸ばして、長い子を決めます。そのあと頂点を位置の順に見て、根と長い子でない子を道の頭とし、頭から長い子をたどって共有配列の区間を 1 つずつ配ります。どれも 1 回の走査で、再帰しません。

計算量は $O(N)$ で、作業領域は頂点あたり 4 個の int です。`merge_children` は初めて呼んだときに骨格の子の CSR を組むので、その分だけ $O(N)$ の時間とメモリが増えます。骨格は `merge_children` を呼ぶ間、この型より長く生きている必要があります。
