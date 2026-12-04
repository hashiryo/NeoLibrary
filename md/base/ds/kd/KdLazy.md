---
title: KD 木 (直方体の作用と直方体の和)
documentation_of: ../../neo/base/ds/kd/KdLazy.hpp
---

K 次元の点の集合について、直方体の範囲への作用を積み、直方体の範囲の値のモノイドの積を答えます。1 点の値の書き換えと取得もできます。

```cpp
template <class pos_t, int K, class M, class A> class KdLazy;
KdLazy(const std::vector<std::array<pos_t, K>>& pt, const std::vector<T>& v);  // 点 pt[i] に値 v[i]
int size() const;
void set(int i, T v);   // 点 i の値を v にする
T get(int i);           // 点 i の値
void apply(const std::array<pos_t, K>& lo, const std::array<pos_t, K>& hi, E e);  // [lo[k], hi[k]) に作用
T prod(const std::array<pos_t, K>& lo, const std::array<pos_t, K>& hi);  // [lo[k], hi[k]) の積
```

モノイドは構造体 `M` で渡します (`using T`、`static T ti()`、`static T op(T a, T b)`)。作用は構造体 `A` で渡します (`using E`、`static void mp(T& v, const E& e)`、`static void cp(E& pre, const E& suf)`)。

`mp` は点の値にも、節が持つ部分木の積にも当てます。積の上でも同じ形で書ける作用を受けるので、和に `v -> a v + b` を当てるときは、値に点の数を並べて `b` の分を点の数に掛けます。直方体の範囲は半開で受け、空なら `ti()` を返します。計算量は、構築が $O(N \log N)$、1 点の更新が $O(\log N)$、直方体の作用と積がならし $O(\sqrt N)$ です。

```cpp
// 動的 2 次元の点の集合: 値 (和 mod p, 点の数) に affine を積み、矩形の和を読む
struct SumCnt {
 unsigned s;
 int c;
};
struct Mon {
 using T= SumCnt;
 static T ti() { return {0, 0}; }
 static T op(T a, T b) { return {(unsigned)((a.s + (unsigned long long)b.s) % MOD), a.c + b.c}; }
};
struct Aff {
 using E= std::array<unsigned, 2>;  // (a, b)
 static void mp(SumCnt& v, const E& f) { v.s= (unsigned)(((unsigned long long)f[0] * v.s + (unsigned long long)f[1] * v.c) % MOD); }
 static void cp(E& pre, const E& suf) {
  pre= {(unsigned)((unsigned long long)suf[0] * pre[0] % MOD), (unsigned)(((unsigned long long)suf[0] * pre[1] + suf[1]) % MOD)};
 }
};
KdLazy<int, 2, Mon, Aff> kd(pt, init);  // まだ足さない点も (和 0, 数 0) で置いておく
kd.set(i, {w, 1});                      // 点 i を有効にする
kd.apply({l, d}, {r, u}, {a, b});       // 矩形の点に w -> a w + b
auto got= kd.prod({l, d}, {r, u});      // 矩形の点の和と数
```

## 中身

1 点につき 1 ノードを置く KD 木です。深さを K で割った余りで軸を選び、その軸の中央値で左右に分けます。直方体が節の外接直方体を丸ごと覆えば節に作用を積み、部分的なら子に配ってから自分の点を見て降ります。積は、丸ごと覆う節の和をそのまま返し、部分的なら作用を配ってから子へ降ります。

## 仲間

- [KdTree](KdTree.md): モノイドの積と点の更新だけ (作用なし)。
- [KdDual](KdDual.md): 環の作用と点の取得だけ (積なし)。

procon-judge の yosupo-dynamic-point-set-rectangle-affine-rectangle-sum (`lib-neo`) と atcoder-s8pc-4-g (`lib-neo.cpp`) で測っています。
