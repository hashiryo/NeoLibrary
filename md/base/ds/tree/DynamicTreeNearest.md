---
title: 一番近い有効な頂点 (点分木)
documentation_of: ../../neo/base/ds/tree/DynamicTreeNearest.hpp
---

[点分木](CentroidTree.md)の上で、有効な頂点を切り替えながら、ある頂点から一番近い有効な頂点までの重みつき距離を答えます。Codeforces 342E の問いです。

```cpp
template <class W = int> class DynamicTreeNearest;
explicit DynamicTreeNearest(const CentroidTree<W>& ct);  // ct はこの型より長く生きていること
void set_active(int v, bool b);  // 頂点 v を有効 (true) か無効 (false) にする
long long nearest(int v) const;  // 一番近い有効な頂点までの距離。有効な頂点が無ければ -1
```

```cpp
DynamicTreeNearest<int> dn(ct);
dn.set_active(0, true);
dn.set_active(5, true);
long long d = dn.nearest(3);
```

重心 `c` ごとに、(`c` からの距離, 頂点) の最小ヒープを持ちます。`v` から見た答えは、`v` の祖先 `c` について「`c` から一番近い有効な頂点までの距離」に `dist(v, c)` を足したものの最小です。`v` と一番近い有効な頂点 `u` の点分木での合流点 `c` では、道が `c` を通るので `dist(v, u) = dist(v, c) + dist(c, u)` になり、ほかの祖先の候補はこれ以上なので、最小が答えになります。

有効にすると、その頂点の祖先のヒープへ 1 つずつ積みます。無効にしてもヒープからは消さず、問いのたびに先頭の無効な頂点を落とします (遅延削除)。距離は木の形だけで決まるので、同じ頂点が有効に戻ったときは古い項目をそのまま使えます。無効な項目が先頭に残っていても、有効に戻っていれば正しい候補です。

計算量は、有効化と無効化が $O(\log N)$、問いが $O(\log N)$ と落とした項目の分 (ならし $O(\log N)$) です。置き場は、積んだ項目の数 (有効にした回数 × 祖先の数) の 8 byte と、重心ごとのヒープの枠 $O(N)$ です。

## 気をつけること

- 有効な頂点が 1 つも無いときは `-1` を返します。距離が負になる重みを渡さないでください。
- `nearest` は `const` ですが、遅延削除のために内部のヒープを書き換えます。
- $n = 1$ でも動きます。頂点 0 を有効にすれば `nearest(0)` は 0、無効なら `-1` です。
