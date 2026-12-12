---
title: 距離 k 以内の値の和 (点分木)
documentation_of: ../../neo/base/ds/tree/DynamicTreeDistanceRangeSum.hpp
---

[点分木](CentroidTree.md)の上で、頂点の値を書き換えながら、ある頂点から重みつき距離 $k$ 以内の頂点の値の和を答えます。洛谷 P6329 の問いです。

```cpp
template <class W = int> class DynamicTreeDistanceRangeSum;
explicit DynamicTreeDistanceRangeSum(const CentroidTree<W>& ct);  // ct はこの型より長く生きていること
void set(int v, long long x);        // 頂点 v の値を x にする
void add(int v, long long x);        // 頂点 v の値に x を足す
long long get(int v) const;          // 頂点 v の今の値
long long sum_within(int v, W k);    // v から距離 k 以内 (dist <= k) の値の和。k < 0 なら 0
```

```cpp
DynamicTreeDistanceRangeSum<int> dr(ct);
dr.set(0, 5);
dr.add(2, 3);
long long s = dr.sum_within(1, 10);
```

重心 `c` ごとに、`c` からの距離を整列して重複を落とした列と、その列の上での点加算・前置和の Fenwick 木 $F_c$ を持ちます。根でない重心 `c` には、`parent(c)` からの距離で同じもの $G_c$ も持ちます。`v` の祖先を根までたどり、

$$
\mathrm{ans} = F_v.\mathrm{pref}(k) + \sum_{c} \left(F_c.\mathrm{pref}(k - d_c) - G_b.\mathrm{pref}(k - d_c)\right)
$$

です。`d_c` は `v` から `c` までの距離、`b` は `c` の子で `v` を含むものです。引く相手を 1 つ下の祖先 `b` にするのが要点で、ここを親と取り違えると、値が二重に引かれて答えが変わります。

更新は、`v` の祖先 `c` の $F_c$ に `dist(v, c)` の位置で、`c` が根でなければ $G_c$ に `dist(v, parent(c))` の位置で足します。距離は構築の時点で全部分かっているので、重心ごとに座標を圧縮して Fenwick 木にします。**F と G の位置は構築のときに求め、頂点ごとに各祖先のぶんを `int` の平らな配列に持ちます**。並びは [CentroidTree](CentroidTree.md) の距離の表と同じで、更新のたびに二分探索をしません。問いの前置和は、距離 `k` を境にした位置を求めるので、二分探索が残ります。

計算量は、構築が $O(N \log^2 N)$、更新と問いが $O(\log^2 N)$ です。更新は位置を先に持つので二分探索がありません。置き場は、距離の列と Fenwick 木を合わせて $O(N \log N)$ の 32 bit と 64 bit と、F と G の位置の `int` を 2 本です。位置の表は頂点ごとに祖先の数の最大の枠を取り、$N = 10^5$ の道 (祖先の数の最大 17) では 2 × 17 × $10^5$ 個の `int` で 13.6 MB (10<sup>6</sup> byte) です。この形で手元のピーク RSS は 50,928〜53,344 KB から 64,288〜66,288 KB に増えました (macOS の Apple clang、2 回の測定)。頂点ごとの並びの距離の表は [CentroidTree](CentroidTree.md) が持ちます。

## 気をつけること

- 引く相手は「`c` の子で `v` を含むもの」`b` です。
- `k` は重みつきの距離と比べます。辺の重みが 1 でないとき、`k` を辺の本数として扱うと答えが変わります。重みが 1 なら、$k = n - 1$ で全部の頂点が入ります。
- 距離がちょうど `k` の頂点は入ります (dist <= k)。
- `k < 0` では 0 を返します。
- $n = 1$ では `F_v` に距離 0 の 1 項だけがあり、`sum_within(v, 0)` は `v` の値です。$n = 2$ では、上の祖先の項が 1 つ入ります。
- 値と和は `long long` です。値の絶対値が大きいときや頂点が多いときは、あふれないかを見てください。
