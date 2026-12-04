---
title: Fenwick 木
documentation_of: ../../neo/base/ds/range/Fenwick.hpp
---

1 点の更新と接頭辞の積を $O(\log n)$ で行う木です。

```cpp
template <class M> struct Fenwick {
  using T = typename M::T;
  explicit Fenwick(int n = 0);              // ti() で埋める
  explicit Fenwick(const std::vector<T>& a);  // 各 i に a[i] を置いた状態を O(n) で作る
  void add(int i, const T& x);  // i 番目 (0 始まり) の値を M::op で x と合わせる
  T prod(int r) const;          // [0, r) の積
  template <class C> int max_right(const C& check) const;  // check(prod(r)) が真になる最大の r
};
```

`M` はセグメント木と同じモノイド (`using T`、`static T ti()`、`static T op(T a, T b)`) です。和にも最大にも使えます。逆元の要らないモノイド (最大、最小、gcd など) をそのまま渡せます。

列から作る口は、列を写してから子の積を親へ足し上げるので $O(n)$ です。0 で埋めてから 1 つずつ `add` すると $O(n \log n)$ かかります。

```cpp
#include "neo/base/ds/range/Fenwick.hpp"
#include "neo/base/ds/range/segtree/Sum.hpp"

std::vector<i64> a = {3, 1, 4, 1, 5};
Fenwick<monoid::Sum<i64>> fw(a);  // a[i] を i 番目に置いた状態
```

`add` は、和のモノイドなら値を足し、最大のモノイドなら値を大きくします。`prod(r)` は接頭辞 `[0, r)` の積です。区間 `[l, r)` の積は、逆元のあるモノイドなら `prod(r)` と `prod(l)` から作れますが、この木はそこまでを持ちません。今の Library の `BinaryIndexedTree::sum(l, r)` に当たる口はないので、和なら `prod(r) - prod(l)` と書いて移してください。

`max_right(check)` は `check(prod(r))` が真になる最大の r (0 以上 n 以下) を返します。前提は [SegmentTree](SegmentTree.md) の `max_right` と同じで、`check(ti())` が真、条件が r の伸びに対して単調なことです。木を上の bit から降りるので O(log n) です。

値が負でない和では、今の Library の `BinaryIndexedTree::find(k)` (`sum(i + 1)` が `k` を超える最初の `i`、つまり `k` 番目 (0 始まり) の要素の位置) は、`max_right([&](T s) { return s <= k; })` と同じ値を返します。`k` が全体の和以上のときは、`find` が -1、`max_right` が n を返します。

```cpp
Fenwick<monoid::Sum<i64>> fw(n);
i64 k = 10;
int pos = fw.max_right([&](i64 s) { return s <= k; });  // 累積和が k を超えない最大の添字 = k 番目の要素の位置
```
