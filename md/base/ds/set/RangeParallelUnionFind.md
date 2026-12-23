---
title: 区間並列 union-find
documentation_of: ../../neo/base/ds/set/RangeParallelUnionFind.hpp
---

位置 0 から n - 1 の素集合を、区間ごとまとめて併合します。

```cpp
class RangeParallelUnionFind {
 public:
  explicit RangeParallelUnionFind(int n = 0);
  int find(int v);                                        // 位置 v の成分の代表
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

## 仕組み

段 $h$ に、長さ $8^h$ の区間どうしの union-find を持ちます。段 $h$ の節点 $v$ は、$v$ から始まる長さ $8^h$ の区間を表します。節点 $u$ と $v$ が同じ成分なら、すべての $j$ について位置 $u + j$ と $v + j$ が併合済み、という意味を持ちます。この関係は推移的なので、区間の端が $8^h$ の倍数に揃っていなくてもかまいません。

長さ $k$ の併合は、次の順に進めます。

1. $k$ 以下でいちばん長い $8^h$ の区間を端から並べて、全体を覆う。最後の 1 つは右端に合わせて重ねるので、多くて 8 個で済む。
2. 区間どうしが段 $h$ で同じ成分なら、併合済みなので何もしない。
3. 違えば段 $h$ で併合し、8 等分した区間を段 $h - 1$ で併合する。段 0 がふつうの union-find で、位置どうしの併合はそこで起きる。

長さが 128 以上の併合では、周期も使います。併合のあと、$\min(a, b)$ から $\max(a, b) + k$ の手前までの成分の列は、周期 $|a - b|$ を持ちます。周期 $p$ の分かっている範囲を 8 個まで覚えておき、新しい併合がその範囲に重なるときは、次のように組を減らします。

- $p$ が $|a - b|$ を割り切れば、両方が範囲に入る組は併合済みなので見ない。
- 割り切らなければ、範囲に入る組のうち $p$ 組だけを併合する。残りは周期から従う。

合わせた範囲は、2 つの周期の最大公約数を周期に持ちます (Fine と Wilf の定理)。同じあたりを何度もずらして併合する入力で効きます。

全体の手間は $O((n \log n + q)\, \alpha(n))$ です。手元 (M2) で、Library Checker の入力 ($n, q \le 5 \times 10^5$) の最大は、周期的なもので 300 ms から 14 ms に、$k$ が大きいもので 75 ms から 10 ms に、$k$ が小さいもので 105 ms から 50 ms ほどになりました (2026-12-23)。前は、長さ $2^t$ の区間で段を作っていました。
