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

モノイドは構造体 `M` で渡します (`using T`、`static T ti()`、`static T op(T a, T b)`)。`M` は可換を前提とします。可換でない `M` を渡したときの積の順は決めません。作用は構造体 `A` で渡します (`using E`、`static void mp(T& v, const E& e)`、`static void cp(E& pre, const E& suf)`)。

`mp` は点の値にも、節が持つ部分木の積にも当てます。積の上でも同じ形で書ける作用を受けるので、和に `v -> a v + b` を当てるときは、値に点の数を並べて `b` の分を点の数に掛けます。直方体の範囲は半開で受け、空なら `ti()` を返します。座標は `pos_t` の最大値より小さいことを前提とします (外接直方体の上端を座標に 1 を足して持つためです)。計算量は、構築が $O(N \log N)$、1 点の更新が $O(\log N)$、直方体の作用と積がならし $O(\sqrt N)$ で、作業領域は $O(N)$ です。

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

葉に 8 点までの束を置く KD 木です。節の添字はセグメント木と同じで、子は `2v` と `2v+1` です。深さを K で割った余りで軸を選び、その軸の中央値で左右に半分に分け、残りが 8 点以下になったら葉にします。点が 8 個より多いとき、葉は 4 点から 8 点の束になり、葉の数は点の数の 8 分の 1 から 4 分の 1 です。節の数はその約 2 倍です。点を 1 つずつ節に置く形より節が減って木が浅くなり、節がキャッシュに載りやすくなります。

内部の節は外接直方体と部分木の値の積と、まだ子に配っていない作用を持ちます。葉は外接直方体と束の点の範囲と、束の点の値の積と、まだ束の点に当てていない作用を持ちます。直方体が節の外接直方体を丸ごと覆えば節に作用を積み、部分的なら子に配ってから降ります。葉に当たったときは、丸ごと覆えば葉に作用を積み、部分的なら葉の作用を束の点の値に配ってから、範囲に入る点にだけ当てます。積は、丸ごと覆う節の和をそのまま返し、部分的なら作用を配ってから子へ降ります。葉に部分的に重なる範囲では、束の点を 1 つずつ見ます (最大 8 点)。

点の値は束の中に置き、点の番号から葉の節と束の中の位置を引けるようにしてあります。1 点の更新は、根から葉まで作用を配り、葉の作用を束の点の値に配ってから書き換えるので、束の中で点を探しません。作業領域は $O(N)$ で、節のほかに、束の順に並べた点の座標と値と、点の番号から葉と位置への添字を持ちます。

束の大きさは 8 です。試作の `kd-bucket` で 4、8、16、32、64 を比べて 8 が一番速く、16 は点を 1 つずつ節に置く形と同じくらいでした。入力の大きさで束の大きさや実装は切り替えません。

## 仲間

- [KdTree](KdTree.md): モノイドの積と点の更新だけ (作用なし)。
- [KdDual](KdDual.md): 環の作用と点の取得だけ (積なし)。

procon-judge の yosupo-dynamic-point-set-rectangle-affine-rectangle-sum (`lib-neo`) と atcoder-s8pc-4-g (`lib-neo.cpp`) で測っています。
