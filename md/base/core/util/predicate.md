---
title: 述語 (Ge、Le)
documentation_of: ../../neo/base/core/util/predicate.hpp
---

「値が x 以上」を表す `Ge<V>` と、「値が x 以下」を表す `Le<V>` です。セグメント木の `max_right` と `min_left` に渡す述語として使います。

```cpp
SegmentTree<monoid::Min<long long>> seg(a);
int r= seg.max_right(l, Ge<long long>{x});   // 最小の i >= l で a[i] < x。無ければ n
int l2= seg.min_left(r, Ge<long long>{x});   // 最小の l で min(a[l], ..., a[r - 1]) >= x
```

`Ge` は最小の木 ([monoid::Min](../../ds/range/segtree/Min.md)、[monoid::AssignMin](../../ds/range/segtree/assign.md)、[monoid::AddMin](../../ds/range/segtree/AddMin.md)) の `max_right` と `min_left` に、`Le` は最大の木 ([monoid::Max](../../ds/range/segtree/Min.md)、[monoid::AssignMax](../../ds/range/segtree/assign.md)、[monoid::AddMax](../../ds/range/segtree/AddMin.md)) の同じ 2 つに渡せます。子を 16 個持つ木では、段ごとに 16 個の子を AVX2 の 1 回の比較と movemask で見て、述語を外れる子へ下りる速い道になります。どちらも `operator()` を持つので、速い道の無い構造 (汎用の [SegmentTree](../../ds/range/SegmentTree.md)、Fenwick など) にも普通の述語として渡せます。答えは、同じ条件のラムダ (`[x](long long v) { return v >= x; }`) を渡したときと変わりません。

速い道に入るのは、述語の値の型が木の値の型に収まるときだけです。同じ型か、木より狭い符号付き整数 (木が `long long` で `Ge<int>` など) が入ります。最小の木の `Ge` と最大の木の `Le` で値の型が収まらないとき (木が `int` で `Ge<long long>` など) は、比べる型が切り詰められて黙って違う答えにならないよう、`static_assert` で組めないようにしてあります。
