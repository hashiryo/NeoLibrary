---
title: 区間並列 union-find
documentation_of: ../../neo/base/ds/set/RangeParallelUnionFind.hpp
---

位置 0 から n - 1 の素集合を、区間ごとまとめて併合します。

```cpp
class RangeParallelUnionFind {
 public:
  explicit RangeParallelUnionFind(int n = 0);
  int find(int v);                                        // 位置 v の成分 (レベル 0 の根)
  bool same(int a, int b);
  int size(int v);                                        // 位置 v の成分の大きさ
  void unite(int k, int a, int b);                        // a + j と b + j (0 <= j < k) を併合
  template <class F> void unite(int k, int a, int b, F&& f);
};
```

`unite(k, a, b)` は、`j = 0, 1, ..., k - 1` のすべてについて位置 `a + j` と `b + j` を併合します (k が 0 なら何もしません)。位置はすべて 0 以上 n 未満であることが前提です。`find`、`same`、`size` はふつうの union-find と同じです。

`f` を渡す版は、位置どうしが併合されるたびに、併合したあとの根 `keep` と吸収された根 `gone` で `f(keep, gone)` を呼びます。成分ごとの値 (和など) を根の番号に紐づけて持つとき、この呼び出しで値を移せます。`f` は位置どうしの併合の回数 (高々 n - 1 回) だけ呼ばれます。

```cpp
RangeParallelUnionFind uf(n);
std::vector<long long> sum(x.begin(), x.end());
long long same_pair_sum = 0;  // Σ_{i < j, 同じ成分} x_i x_j
for (auto [k, a, b] : queries) {
  uf.unite(k, a, b, [&](int keep, int gone) {
    same_pair_sum += sum[keep] * sum[gone];
    sum[keep] += sum[gone];
  });
}
```

`x_i x_j` の積は法 998244353 などで見るときは、呼ぶ側で剰余を取ります。

## 中身

長さ $2^t$ の区間ごとの union-find を、レベル t に持ちます。レベル t の節点 v は、始まりが v で長さが $2^t$ の区間を表し、節点 u と v が同じ成分なら、すべての j について位置 $u + j$ と $v + j$ が併合済み、という意味を持ちます。この意味は推移的なので、区間の端が $2^t$ の倍数に揃っていなくてもかまいません。

クエリの長さ k の区間は、大きいほうから順に 2 の冪の区間に分けます (高々 popcount(k) 個)。各ブロックについて、2 つのレベル t の節点が同じ成分かを先に見て、同じならその区間の位置はすべて併合済みなので降りません。違えばレベル t の節点を併合してから、2 つの半分 (レベル t - 1) に降ります。レベル 0 がふつうの union-find で、位置どうしの併合はそこで起きます。

位置どうしの併合は高々 n - 1 回で、1 回の併合は $O(\alpha(n))$、1 つのクエリは $O(\mathrm{popcount}(k) \log n\, \alpha(n))$、全体で $O((n + q) \log n\, \alpha(n))$ です。
