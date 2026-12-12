---
title: 値つきの距離の和 (点分木)
documentation_of: ../../neo/base/ds/tree/DynamicTreeDistanceSum.hpp
---

[点分木](CentroidTree.md)の上で、頂点の値を書き換えながら、ある頂点から見た「値つきの距離の和」$\sum_w \mathrm{val}(w)\,\mathrm{dist}(v, w)$ を答えます。値がすべて 0 以上のときは、木 (連結) であれば、この和を最小にする頂点とその最小値も返せます。

```cpp
template <class W = int> class DynamicTreeDistanceSum;
DynamicTreeDistanceSum(const CentroidTree<W>& ct);
                                // ct は木 (連結) から作った点分木。この型より長く生きていること
void set(int v, long long x);   // 頂点 v の値を x にする
void add(int v, long long x);   // 頂点 v の値に x を足す
long long get(int v) const;     // 頂点 v の今の値
long long sum_distance(int v) const;  // v から見た値つきの距離の和
std::pair<long long, int> argmin_sum_distance() const;  // 最小値 (first) と、それを与える頂点 (second)
```

```cpp
CentroidTree<int> ct(n, es);
DynamicTreeDistanceSum<int> ds(ct);
ds.set(0, 5);
ds.add(2, 3);
long long s = ds.sum_distance(1);
auto [best, u] = ds.argmin_sum_distance();  // 木で、値がすべて 0 以上のときだけ
```

重心 `c` の成分について、$S_c = \sum \mathrm{val}(w)$ と $D_c = \sum \mathrm{val}(w)\,\mathrm{dist}(c, w)$ を持ちます。`v` から `c` までの距離を $d_c$ とします。`v` の祖先を根までたどり、`c` より下の側 (`v` を含む枝) は、`c` の子 `b` の成分の $T_b = \sum \mathrm{val}(w)$ と $U_b = \sum \mathrm{val}(w)\,\mathrm{dist}(\mathrm{parent}(b), w)$ で引きます。

$$
\mathrm{ans} = D_v + \sum_{c} \left(D_c + S_c d_c - U_b - T_b d_c\right)
$$

和は `v` より上の祖先 `c` を回り、`b` は `c` の子で `v` を含むものです。`v` を含む枝の分は下の重心で数え、`c` では引くことで、二重に数えるのを消します。

更新では、`v` の祖先すべての $S$ と $D$ と、1 つ下の祖先 `b` の $T$ と $U$ を直します。

## 和を最小にする頂点

$F(u) = \sum_w \mathrm{val}(w)\,\mathrm{dist}(u, w)$ を最小にする頂点は、どの隣を切っても残りの和が全体の半分以下になる頂点です。`argmin_sum_distance` は、点分木を根から降りて、その頂点を探します。木 (連結) のときだけ使えます。

- 重心 `c` の子 `b` について、原木の辺 `(c, a)` の向こう側 ($a$ は `b` の成分の取付の辺の相手) の和を $W_b$ とします。$F(a) - F(c) = \mathrm{dist}(c, a)\,(V - 2W_b)$ なので、$W_b > V/2$ の向きにだけ降ります。そのような向きはたかだか 1 つです。
- $W_b$ は、子の成分の和 $S_b$ に、成分 $C_c$ の外から来る分を足したものです。外は、`c` の祖先 $a_i$ ごとの殻 $C_{a_i} \setminus C_{a_{i-1}}$ ($a_0 = c$) に分かれます。殻 $i$ は $\mathrm{att}(a_{i-1})$ の向きから入るので、どの殻がどの子から入るかは木の形だけで決まります。構築のときに、$C_a$ を $\mathrm{att}(a)$ から幅優先で回って、各頂点から $\mathrm{att}(a)$ へ向かう最初の辺を求め、子の番号に直して平らな配列に持ちます。
- 殻を受けない子の $W_b$ は $S_b$ だけなので、重心ごとに子の $S$ の最大をトーナメント木で持ちます。問いでは、$S$ が最大の子と、殻を受ける子 (祖先の数以下) だけを見ます。子の数に比例しません。

値が負の頂点があると、和を最小にする頂点の探し方が成り立たないので、`argmin_sum_distance` は assert で止まります。森を渡したときも、全体の和を 1 つの根から決めることができないので、デバッグの assert で止まります (点分木の根が 2 つ以上あるときです)。値がすべて 0 のときは、点分木の根を返します。最小になる頂点が複数あるときは、そのうちの 1 つを返します。

`get`、`set`、`add`、`sum_distance` は、森でも成分ごとに正しく動きます。`sum_distance(v)` は `v` と同じ木の頂点の値だけを足し、ほかの木の値は寄与しません。

計算量は、構築 $O(N \log N)$、更新が $O(\log N \cdot \log D)$ (祖先をたどるたびに、親の重心のトーナメント木を直す。$D$ は点分木の子の数の最大)、問いが $O(\log^2 N)$ です。次数が小さい木では、更新は $O(\log N)$ で済みます。

置き場は、重心ごとに 64 bit を 4 本と、頂点ごとの値、殻の表が $n \times (\log_2 N + 1)$ 個の `int`、トーナメント木が重心あたり子の数の 2 倍以下、ほかに区切りの配列と並びの配列です。$N = 10^5$ の道で、この型の分が 16 MB ほどです。殻の向きの表は点分木が持っている原木の隣接から作るので、原木の隣接の 2.0 MB は点分木の側に入ります。

## 気をつけること

- 引く相手は「`c` の子で `v` を含むもの」`b` です。親と取り違えると、値が二重に引かれて答えが変わります。
- 値と和は `long long` です。値の絶対値が大きいときや頂点が多いときは、あふれないかを見てください。
- $n = 1$ では `ans = D_v = 0` です。$n = 2$ では、`v` の祖先が 2 つあり、上の項が 1 つ入ります。
- `argmin_sum_distance` は、木 (連結) で、値がすべて 0 以上のときだけ使えます。森を受けたり値が負になったりしうるときは `sum_distance` だけを使ってください。デバッグの assert は、木でないときと負の値があるときに止まります。
- 殻の向きの表は、点分木が持っている原木の隣接から作ります。点分木を作ったときの辺の列がそのまま使われるので、`ct` と別の辺の列が食い違うことはありません。点分木を別の辺の列で作り直したときは、この型も作り直してください。
