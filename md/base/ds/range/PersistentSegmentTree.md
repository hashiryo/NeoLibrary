---
title: 永続セグメント木
documentation_of: ../../neo/base/ds/range/PersistentSegmentTree.hpp
---

モノイドを渡す永続セグメント木です。`set` と `mul` が新しい版を返し、版の写しは根 1 個です。1 回の更新で根から葉への道の節を作り直すので、O(log n) 個の節が増えます。

```cpp
template <class M> class PersistentSegmentTree;
PersistentSegmentTree(int n);                 // ti() で埋めた 1 版
PersistentSegmentTree(const std::vector<T>& a);
int size() const;
T get(int i) const;
T prod(int l, int r) const;
T all_prod() const;
template <class C> int max_right(int l, const C& check) const;
template <class C> int min_left(int r, const C& check) const;
template <std::size_t N, class C> static int max_right(const std::array<PersistentSegmentTree, N>& vs, int l, const C& check);
template <std::size_t N, class C> static int min_left(const std::array<PersistentSegmentTree, N>& vs, int r, const C& check);
static int kth(const PersistentSegmentTree& a, const PersistentSegmentTree& b, int k);
template <std::size_t N> static int kth(const std::array<PersistentSegmentTree, N>& vs, const std::array<int, N>& sign, int k);
PersistentSegmentTree set(int i, T x) const;  // 新しい版
PersistentSegmentTree mul(int i, T x) const;  // a[i] = op(a[i], x)
static void reserve(std::size_t n);
static bool pool_empty();
static void gc(std::vector<PersistentSegmentTree>& vs);
```

`M` の決まりは [SegmentTree](SegmentTree.md) と同じです。`using T`、`static T ti()`、`static T op(T a, T b)` を渡します。

```cpp
using PST = PersistentSegmentTree<monoid::Sum<i64>>;
PST v0(n);
PST v1 = v0.set(3, 5);
PST v2 = v1.mul(4, 2);
PST v3 = v1;              // 根を写すだけ (O(1))
i64 s = v2.prod(0, n);
```

版の列を `vector` に持ち、新しい版を積む形がよくあります。値の順位を葉に持つ木で `seg[i]` を「先頭 i 個を置いた版」にすると、`kth` で区間の k 番目を引けます。

```cpp
using PST = PersistentSegmentTree<monoid::Sum<int>>;
std::vector<PST> seg(n + 1);
seg[0] = PST(m);  // 値 0 から m - 1 を葉に持つ空の版 (0 <= a[i] < m)
for (int i = 0; i < n; ++i) seg[i + 1] = seg[i].set(a[i], 1);  // 新しい版を積む
int v = PST::kth(seg[l], seg[r], k);  // a[l..r) の k 番目 (0 始まり) に小さい値
```

## 2 版の差

`T` が整数 (数え上げ) のとき、次の 2 つが使えます。

- `kth(a, b, k)`: 版 b と版 a の差の k 番目 (0 始まり) の位置。
- `max_xor(a, b, x)`: 版 b と版 a の差の値のうち、x との xor が最大になるものの xor。

`kth` は符号つきの複数の版でも引けます。`sign[i]` が 1 なら足し、-1 なら引いた和を 1 本の木とみなして、k 番目 (0 始まり) の位置を 1 回の降下で返します。版はどれも同じ大きさで、和の全体が k + 1 個以上あることが前提です。

```cpp
// seg_v は頂点 v までの値の個数の版。道 v-w の上の個数は seg_v + seg_w - seg_lca - seg_parent(lca)。
std::array<PST, 4> vs{seg_v, seg_w, seg_lca, seg_lcap};
std::array<int, 4> sign{1, 1, -1, -1};
int pos = PST::kth(vs, sign, k - 1);  // 道の上の k 番目 (1 始まり) の値の位置
```

`prod_diff(a, b, l, r, sub)` は、版 b と版 a の `[l, r)` の差を、覆う節ごとに `sub(版 b の値, 版 a の値)` で求めて `op` でまとめます。`sub` は呼ぶ側が渡します。和なら `[](T b, T a) { return b - a; }`、 (個数, 和) なら両方の引き算です。

## 二分探索

`max_right(l, check)` は `check(prod(l, r))` が真になる最大の r、`min_left(r, check)` は真になる最小の l を返します。前提は [SegmentTree](SegmentTree.md) の 2 つと同じで、`check(ti())` が真で、条件が区間の伸びに対して単調なことです。

```cpp
using PST = PersistentSegmentTree<monoid::Sum<i64>>;
PST v(n);
i64 k = 10;
int r = v.max_right(0, [k](i64 s) { return s <= k; });  // prod(0, r) <= k を満たす最大の r
```

複数の版を渡す形は、N 本の版を 1 回の降下で扱います。`check` は各版の `prod(l, r)` の並び `std::array<T, N>` を受けます。版はどれも同じ大きさ (同じ大きさの木から作った版) で、違えば `assert` で止まります。前提は 1 本のときと同じで、`check(全部の ti())` が真で、並びの各成分が区間の伸びに対して単調なことです。

木の道の上の k 番目 (1 始まり) は、根からの値の個数を持つ 4 本の版の差を、この形で 1 回の降下で引けます。差の各成分が非負で単調なときに使えます。同じ k 番目は「2 版の差」の符号つきの `kth` でも引けます。こちらは check を呼ばずに左の子の個数だけで降りるので、k 番目を引くだけなら `kth` のほうが速いです。

```cpp
// seg_v は頂点 v までの値の個数の版。道 v-w の上の個数は seg_v + seg_w - seg_lca - seg_parent(lca)。
std::array<PST, 4> vs{seg_v, seg_w, seg_lca, seg_lcap};
int pos = PST::max_right(vs, 0, [k](std::array<i64, 4> c) { return c[0] + c[1] - c[2] - c[3] < k; });
```

## 置き場

節は型ごとに 1 本の置き場に取り、0 番を空の節 (子が自分、値は `ti()`) にします。`reserve` で先に取ると、配列を作り直す分を省けます。`pool_empty()` が真を返したら、生きている版を渡して `gc` を呼んでください。`gc` は渡した版から届く節だけを前へ詰め、版どうしで共有する節は共有したまま残します。渡さなかった版は使えなくなります。

```cpp
vector<PST> ver(q + 1);
ver[i] = ver[j].set(k, x);
if (PST::pool_empty()) PST::gc(ver);
```

## 測った値

静的な range-kth-smallest、static-range-sum-with-upper-bound、rectangle-sum は wavelet matrix の方が速いです。版が要る問い合わせと、`max_xor` のように値の bit を使う問い合わせで使います。手元の値と自作問題の結果は algo-notes の `notes/persistent-data-structures.md` にあります。
