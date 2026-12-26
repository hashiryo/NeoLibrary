---
title: KD 木 (直方体の範囲の積)
documentation_of: ../../neo/base/ds/kd/KdTree.hpp
---

K 次元の点の集合について、直方体の範囲か球に入る点の値のモノイドの積を答えます。点の値は書き換えや、モノイドで足すことができます。

```cpp
template <class pos_t, int K, class M> class KdTree;
KdTree(const std::vector<std::array<pos_t, K>>& pt, const std::vector<T>& v);  // 点 pt[i] に値 v[i]
int size() const;
void set(int i, T v);   // 点 i の値を v にする
void mul(int i, T v);   // 点 i の値を op(今の値, v) にする
T prod(const std::array<pos_t, K>& lo, const std::array<pos_t, K>& hi) const;  // [lo[k], hi[k]) の積
T prod_ball(const std::array<pos_t, K>& c, long long r2) const;  // 中心 c、半径の 2 乗 r2 の球の積
std::vector<T> enum_cuboid(const std::array<pos_t, K>& lo, const std::array<pos_t, K>& hi) const;  // [lo[k], hi[k]) に入る点の値の列
```

モノイドは構造体 `M` で渡します (`using T`、`static T ti()`、`static T op(T a, T b)`)。`op` は可換とします。可換でない `M` を渡したときの積の順は決めません。範囲は半開で受け、空なら `ti()` を返します。球は中心と半径の 2 乗で受け、距離は各軸の差の 2 乗の和です。球が空なら (r2 < 0 でも) `ti()` を返します。同じ座標の点が複数あってもかまいません。座標は `pos_t` の最大値より小さいことを前提とします (外接直方体の上端を座標に 1 を足して持つためです)。球の問いは、各軸の差の 2 乗の和が 64 bit に収まることを前提とします。計算量は、構築が $O(N \log N)$、1 点の更新が $O(\log N)$、直方体と球の積が $O(\sqrt N)$ です。`enum_cuboid` の列の順序は問わず、走査は $O(\sqrt N + k)$ (k は出る点の数) です。

今の Library の `KDTree` から移すときは、直方体が半開 `[lo, hi)` なのに注意します。今の Library の `prod_cuboid` と `apply_cuboid` と `enum_cuboid` は閉区間を受けるので、`hi` を 1 足します。

```cpp
// 円に入る点の数 (AOJ 1023 の形)。各点の値を 1 にして、円の中の値を足す
struct Count {
 using T= int;
 static T ti() { return 0; }
 static T op(T a, T b) { return a + b; }
};
KdTree<int, 2, Count> kd(pt, std::vector<int>(n, 1));
long long ans= 0;
for(auto [x, y]: query) ans+= kd.prod_ball({x, y}, (long long)r * r);
```

## 中身

1 点につき 1 ノードを置く形です。深さを K で割った余りで軸を選び、その軸の中央値で左右に分けます。各節は外接直方体と、自分の点の値と、部分木のモノイドの値を持ちます。範囲の積は、外接直方体が範囲に入る節を丸ごと足し、交わらない節を打ち切り、どちらでもない節は自分の点を見てから子へ降ります。

球の積は `KdBall` の数え上げと同じ枝刈りです。外接直方体との距離の下限が `r2` を超える節を打ち切り、上限が `r2` 以下なら節をまとめて返し、どちらでもない節は自分の点を見てから子へ降ります。

点を葉だけに置く完全 2 分木の形 (ノードが 2N) より、同じ範囲を覆うのにたどるノードが半分で済みます。procon-judge の yuki 1600 (長方形の最小)、yuki 1625 (点の最大更新と長方形の最大)、hackerrank grid-xor-query (長方形の XOR) で、今の Library の KDTree と並ぶか上回りました (1600 は 52 ms 対 52 ms、1625 は 470〜504 ms 対 479 ms、grid-xor は 1165 ms 対 1254 ms、手元の M2)。
