---
title: 値つきの距離の和 (点分木)
documentation_of: ../../neo/base/ds/tree/DynamicTreeDistanceSum.hpp
---

[点分木](CentroidTree.md)の上で、頂点の値を書き換えながら、ある頂点から見た「値つきの距離の和」$\sum_w \mathrm{val}(w)\,\mathrm{dist}(v, w)$ を答えます。

```cpp
template <class W = int> class DynamicTreeDistanceSum;
explicit DynamicTreeDistanceSum(const CentroidTree<W>& ct);  // ct はこの型より長く生きていること
void set(int v, long long x);   // 頂点 v の値を x にする
void add(int v, long long x);   // 頂点 v の値に x を足す
long long get(int v) const;     // 頂点 v の今の値
long long sum_distance(int v) const;  // v から見た値つきの距離の和
```

```cpp
DynamicTreeDistanceSum<int> ds(ct);
ds.set(0, 5);
ds.add(2, 3);
long long s = ds.sum_distance(1);
```

重心 `c` の成分について、$S_c = \sum \mathrm{val}(w)$ と $D_c = \sum \mathrm{val}(w)\,\mathrm{dist}(c, w)$ を持ちます。`v` から `c` までの距離を $d_c$ とします。`v` の祖先を根までたどり、`c` より下の側 (`v` を含む枝) は、`c` の子 `b` の成分の $T_b = \sum \mathrm{val}(w)$ と $U_b = \sum \mathrm{val}(w)\,\mathrm{dist}(\mathrm{parent}(b), w)$ で引きます。

$$
\mathrm{ans} = D_v + \sum_{c} \left(D_c + S_c d_c - U_b - T_b d_c\right)
$$

和は `v` より上の祖先 `c` を回り、`b` は `c` の子で `v` を含むものです。`v` を含む枝の分は下の重心で数え、`c` では引くことで、二重に数えるのを消します。

更新では、`v` の祖先すべての $S$ と $D$ と、1 つ下の祖先 `b` の $T$ と $U$ を直します。

計算量は構築 $O(N \log N)$、更新と問いが $O(\log N)$ です。置き場は重心ごとに 64 bit を 4 本と、頂点ごとの値で $O(N)$ です。

## 気をつけること

- 引く相手は「`c` の子で `v` を含むもの」`b` です。親と取り違えると、値が二重に引かれて答えが変わります。
- 値と和は `long long` です。値の絶対値が大きいときや頂点が多いときは、あふれないかを見てください。
- $n = 1$ では `ans = D_v = 0` です。$n = 2$ では、`v` の祖先が 2 つあり、上の項が 1 つ入ります。
