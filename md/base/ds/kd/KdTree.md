---
title: KD 木 (直方体と球の積、作用、点の更新、最近傍)
documentation_of: ../../neo/base/ds/kd/KdTree.hpp
---

K 次元の点の集合について、直方体か球の範囲に入る点の値のモノイドの積、範囲への作用、点の数え上げと列挙、最近傍を答えます。点の値は書き換えと取得ができます。

```cpp
template <class pos_t, int K, class M = void> class KdTree;
using Pos = std::array<pos_t, K>;
KdTree();
explicit KdTree(const std::vector<Pos>& pt);                                  // M = void。値を持たない
KdTree(const std::vector<Pos>& pt, const std::vector<int>& id);               // M = void。点 i の番号は id[i]
KdTree(const std::vector<Pos>& pt, const std::vector<T>& v);                  // 点 pt[i] に値 v[i]
int size() const;
void set(int i, T v);                                                         // 点 i の値を v にする
void mul(int i, const T& v);                                                  // 点 i の値を op(今の値, v) にする
T get(int i) const;                                                           // 点 i の値
T prod(const Pos& lo, const Pos& hi);                                         // [lo[k], hi[k]) の積
T prod_ball(const Pos& c, long long r2);                                      // 中心 c、半径の 2 乗 r2 の球の積
void apply(const Pos& lo, const Pos& hi, const E& e);                         // [lo[k], hi[k]) の点に作用
void apply_ball(const Pos& c, long long r2, const E& e);                      // 球の点に作用
std::vector<T> enum_cuboid(const Pos& lo, const Pos& hi) const;               // [lo, hi) に入る点の値の列
int count(const Pos& lo, const Pos& hi) const;                                // [lo, hi) に入る点の数
int count_ball(const Pos& c, long long r2) const;                             // 球に入る点の数
template <class F> void search(const Pos& lo, const Pos& hi, const F& f) const;       // 入る点の番号を f に渡す
template <class F> void search_ball(const Pos& c, long long r2, const F& f) const;    // 球に入る点の番号を f に渡す
std::pair<int, long long> nearest(const Pos& c) const;                        // 一番近い点の番号と距離の 2 乗。点が無ければ {-1, -1}
long long nearest2(const Pos& c) const;                                       // 一番近い点までの距離の 2 乗。点が無ければ -1
```

値の構造体 `M` は、使う口に合わせてモノイドと作用を 1 つの構造体に並べます。`M = void` にすると座標だけを持ち、数え上げと列挙、最近傍だけを使います。

- モノイド: `using T`、`static T ti()`、`static T op(T a, T b)`。`op` は可換とします。可換でない `M` を渡したときの積の順は決めません。
- 作用: `using T`、`using E`、`static void mp(T& v, const E& e)`、`static void cp(E& pre, const E& suf)`。`mp` は点の値にも部分木の積にも当てます。`cp(pre, suf)` は、先に `pre` を当ててから `suf` を当てた作用にします。作用が節の点の数を受けるときは、`static void mp(T& v, const E& e, int len)` の形にします (`len` は節の点の数。点 1 つのときは 1)。
- `using commute;` は `op` が可換であることの印です。付いていると、`mul` は節の和を足すだけで済みます。

直方体の範囲は半開 `[lo[0], hi[0]) × …` で受け、空なら積は `ti()`、数は 0、列挙は空です。球は中心 `c` と半径の 2 乗 `r2` で受け、距離は各軸の差の 2 乗の和です。球が空なら (`r2 < 0` でも) 同じです。点 `i` は構築に渡した順の番号 (0 から `n - 1`) です。`id` を渡したときは、`search`、`search_ball`、`nearest` が `id[i]` を返します。同じ座標の点が複数あってもかまいません。座標は `pos_t` の端の値まで使えます。球の問いは、各軸の差の 2 乗の和が 64 bit に収まることを前提とします。`T` と `E` は既定で作れることが要ります。

計算量は、構築が $O(N \log N)$、1 点の更新が $O(\log N)$、直方体と球の積・作用・数え上げがならし $O(\sqrt N)$、列挙が $O(\sqrt N + \text{出る点の数})$、最近傍が平均 $O(\log N)$ です。積の口 (`prod` と `prod_ball`) は、作用を持つ `M` では作用を子に配るので `const` ではありません。作用を持たない `M` では `const` で呼べます。

今の Library の `KDTree` から移すときは、直方体が半開 `[lo, hi)` なのに注意します。今の Library の `prod_cuboid` と `apply_cuboid` と `enum_cuboid` は閉区間を受けるので、`hi` を 1 足します。

前の KdLazy、KdDual、KdBall はこの型にまとめました。KdLazy のモノイドと作用は `M` 1 つ (`T`、`E`、`mp`、`cp` を並べる) に、KdDual の環と (a, b) は作用の構造体と `E` に置き換えます。KdBall は `M = void` の `KdTree<pos_t, K>` に置き換え、`count` と `search` は `count_ball` と `search_ball` と読み替えます (`nearest2` は同じです)。

`M` には、区間の木と同じ形の構造体がそのまま渡せます。例えば、点の値に作用して読むだけなら [monoid::Affine](../../core/algebra/monoid/Affine.md)、作用と和なら `monoid::AffineSum`、加算と最小値なら [monoid::AddMin](../../core/algebra/monoid/AddMin.md) です。

CI の x64-gcc (run 52638507661) で、同じ問題の前の型の提出と比べました (左が新しい型、右が前の型)。直方体の積は、yuki 1600 が 255 ms 対 746 ms、yuki 1625 が 246 ms 対 517 ms、grid-xor-query が 295 ms 対 913 ms、joisc 2019 が 643 ms 対 1328 ms でした。作用と和 (yosupo の affine と和) は最大 1419 ms 対 1660 ms、合計 7227 ms 対 12141 ms、作用と点の取得 (yuki 2342) は 404 ms 対 942 ms、球の列挙と最近傍は 277 ms 対 499 ms でした。

```cpp
// 円に入る点の数 (AOJ 1023 の形)。各点の値を 1 にして、円の中の値を足す
struct Count {
 using T= int;
 static T ti() { return 0; }
 static T op(T a, T b) { return a + b; }
};
std::vector<std::array<int, 2>> pt, query;
std::vector<int> v(pt.size(), 1);
KdTree<int, 2, Count> kd(pt, v);
long long ans= 0;
for(auto [x, y]: query) ans+= kd.prod_ball({x, y}, (long long)r * r);
```

```cpp
// 動的 2 次元の点の集合: 値 (和 mod p, 点の数) に affine を積み、矩形の和を読む
struct SumCnt {
 unsigned s;
 int c;
};
struct Mon {
 using T= SumCnt;
 using E= std::array<unsigned, 2>;  // (a, b)
 static T ti() { return {0, 0}; }
 static T op(T a, T b) { return {(unsigned)((a.s + (unsigned long long)b.s) % MOD), a.c + b.c}; }
 static void mp(SumCnt& v, const E& f) { v.s= (unsigned)(((unsigned long long)f[0] * v.s + (unsigned long long)f[1] * v.c) % MOD); }
 static void cp(E& pre, const E& suf) {
  pre= {(unsigned)((unsigned long long)suf[0] * pre[0] % MOD), (unsigned)(((unsigned long long)suf[0] * pre[1] + suf[1]) % MOD)};
 }
};
KdTree<int, 2, Mon> kd(pt, init);  // まだ足さない点も (和 0, 数 0) で置いておく
kd.set(i, {w, 1});                  // 点 i を有効にする
kd.apply({l, d}, {r, u}, {a, b});   // 矩形の点に w -> a w + b
auto got= kd.prod({l, d}, {r, u});  // 矩形の点の和と数
```

```cpp
// 円に入る点に 2 倍して 1 を足し、点の値を読む (yuki 2342 の球の作用の形)。作用だけの構造体を渡す
struct Affine {
 using T= long long;
 using E= std::array<long long, 2>;
 static void mp(long long& v, const E& e) { v= e[0] * v + e[1]; }
 static void cp(E& a, const E& b) { a= {b[0] * a[0], b[0] * a[1] + b[1]}; }
};
KdTree<int, 2, Affine> kd(pt, init);
kd.apply_ball({x, y}, (long long)r * r, {2, 1});
for(int i= 0; i < n; ++i) std::cout << kd.get(i) << '\n';
```

```cpp
// 座標だけを持つ (M = void): 球に入る点の数、列挙、最近傍
KdTree<int, 2> kd(pt);
long long cnt= kd.count_ball({l, u}, (long long)r * r);
kd.search_ball({l, u}, (long long)r * r, [&](int j) { /* 点 j */ });
long long d2= kd.nearest2({l, u});
auto [j, d]= kd.nearest({l, u});
```

## 中身

8 分の KD 木です。1 節が 8 つの子を持ち、子の外接直方体 (閉区間) と部分木の積とまだ子に配っていない作用を 8 つずつ並べ、8 つをまとめて AVX2 (x86 は `immintrin.h`、ほかは SIMDe) で比べます。葉は 16 点までの束にし、深さを K で割った余りで軸を選び、その軸の中央値で分けます。木は幅優先の順に節を並べます。

直方体が子の外接直方体を丸ごと覆えば子に作用を積み、部分的なら子に配ってから降ります。積は、丸ごと覆う子の積をそのまま足し、部分的なら作用を配ってから降ります。球は、外接直方体との距離の下限が `r2` を超える子を打ち切り、上限が `r2` 以下ならまとめて扱います。最近傍は近い側の子から降ります。残っている作用は、下の段ほど先に掛かったものとして `get` と `enum_cuboid` で当てます。`set` は根から葉まで作用を配ってから書きます。

葉の大きさは 16 です。試作の `kd-w8` で 8、16、32 と比べて 16 が一番安定し、選ばれていない所に単位元を畳む版は遅かったので、葉 16 点の形だけにしています。

## ほかの部品との関係

- [PointRectangleAffineKDTree](PointRectangleAffineKDTree.md): 点の値の長方形アフィン変換と長方形の和だけなら、こちらが 3 倍ほど速いです。
