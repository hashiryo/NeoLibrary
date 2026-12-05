---
title: KD 木 (球に入る点の数え上げ・列挙・最近傍)
documentation_of: ../../neo/base/ds/kd/KdBall.hpp
---

K 次元の点の集合について、中心と半径の 2 乗で決まる球に入る点を数える、列挙する、一番近い点までの距離を引く、ができます。点は作ったあと変えられません。

```cpp
template <class pos_t, int K> class KdBall;
KdBall(const std::vector<std::array<pos_t, K>>& pt, const std::vector<int>& id);  // 点の番号は id
int size() const;
long long count(const std::array<pos_t, K>& c, long long r2) const;  // 半径の 2 乗 r2 の球に入る点の数
template <class F> void search(const std::array<pos_t, K>& c, long long r2, F f) const;  // 入る点の番号を f に渡す
long long nearest2(const std::array<pos_t, K>& c) const;  // 一番近い点までの距離の 2 乗。点が無ければ -1
```

距離は各軸の差の 2 乗の和で、64 bit の整数で持ちます。座標が $10^9$ までなら距離の 2 乗は $2 \times 10^{18}$ に収まります。数え上げは $O(\sqrt N)$、列挙は $O(\sqrt N + \text{出る点の数})$、最近傍は平均 $O(\log N)$ です。

## 中身

1 点につき 1 ノードを置く KD 木です。球との距離の下限が半径の 2 乗を超える節を打ち切り、上限が半径の 2 乗以下なら節をまとめて数えます。最近傍は近い側の子から降り、外接直方体との距離が今の最善以上になったら打ち切ります。

procon-judge の self-kd-tree-nearest (2 万点 2 万クエリ) で、今の Library の KDTree が 162〜170 ms のところ 127〜140 ms でした (手元の M2)。
