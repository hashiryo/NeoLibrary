---
title: KD 木 (直方体の作用と点の取得)
documentation_of: ../../neo/base/ds/kd/KdDual.hpp
---

K 次元の点の集合に、直方体の範囲への作用 `v -> a v + b` を積み、点の値を読めます。

```cpp
template <class Ring, int K> class KdDual;
KdDual(const std::vector<std::array<int, K>>& pt, const std::vector<W>& init);  // 点 pt[i] の初期値 init[i]
int size() const;
void apply(const std::array<int, K>& lo, const std::array<int, K>& hi, W a, W b);  // [lo, hi) に作用
W get(int i);  // 点 i の値
```

環は構造体 `Ring` で渡します (`using W`、`static W mul`、`static W add`、`static W one`、`static W zero`)。64 bit の整数なら `KdRingI64`、mod 998244353 なら `KdRingMod998` を使います。足すだけのときは `a = 1` を渡します。作用は順序を持つので、`get` は根からその節まで作用を配ってから読みます。

## 中身

1 点につき 1 ノードを置く KD 木です。直方体が節の外接直方体を丸ごと覆えば節に作用を積み (自分の点の値にも当てる)、部分的なら子に配ってから自分の点を見て降ります。

procon-judge の yuki 2342 (部分木・球・道へのアフィンと点の取得)、atcoder past202004-n (正方形の加算と点の取得) で、今の Library の KDTree より 1.5 割ほど速いです (入出力込み、手元の M2)。
