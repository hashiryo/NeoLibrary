---
title: Cartesian 木
documentation_of: ../../neo/base/ds/tree/CartesianTree.hpp
---

列 $a$ の Cartesian 木です。各頂点 $i$ の部分木が、$i$ の値が最小 (`is_min = false` なら最大) になる連続区間に対応します。等しい値があるときは、添字の小さいほうを上にします。

```cpp
template <class Vec> CartesianTree(const Vec& a, bool is_min= true);
std::array<int, 2> children(int i) const;  // (左の子, 右の子)。いない子は -1
int parent(int i) const;                  // 親。根は -1
int root() const;                         // 根。空の列なら -1
std::array<int, 2> range(int i) const;    // i の値が最小 (最大) になる区間 [l, r)
```

`range(i)` は、$a_i$ が最小 (最大) になる最大の区間です。左には $a_i$ より小さい (大きい) 値まで、右には $a_i$ 以下の (以上の) 値まで伸びます。等しい値の頂点が並んでいるときは、そのうち添字がいちばん小さい頂点が区間を持つので、どの連続部分区間も、その最小 (最大) の代表をちょうど 1 つ持ちます。

```cpp
// すべての連続部分区間の最小の総和。i が代表になる区間は (i - l + 1)(r - i) 個
CartesianTree t(a);
long long sum= 0;
for(int i= 0; i < n; ++i) {
 auto [l, r]= t.range(i);
 sum+= (long long)a[i] * (i - l + 1) * (r - i);
}
```

木を下から DP する使い方 (ABC 275 Ex の形) では、`root()` から `children(i)` をたどります。

## 中身

単調スタックの 1 回の走査で作ります。左から i を見て、`a[i]` より大きい (小さい) 値をポップします。ポップした頂点の区間の右端は i で、最後にポップした頂点が i の左の子です。残ったスタックの一番上は i の親で、i はその右の子になります (あとで i がポップされれば、ポップした頂点が親を引き継ぎます)。O(n) です。

返す値は今の Library の `misc/CartesianTree.hpp` と同じです。乱択 20 万列 (n ≤ 8、等しい値の多い列、最小と最大の両方) で、区間と子と親と根が、単調スタックを左右から 2 回使う前の作りと一致することを確かめています。空の列の `root()` は、今の Library では値が決まらないので、neo では -1 にしています。手元 (M2) では、n = 10^6 の乱数の列の構築が 34 ms から 14 ms になりました。
