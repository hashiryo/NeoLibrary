---
title: 区間 chmin・chmax・加算と区間の歴史最大 (ChminChmaxAddHistoryTree)
documentation_of: ../../neo/base/ds/range/segtree/AddChminChmaxHistory.hpp
---

区間加算、区間 chmin、区間 chmax と、区間の和、最大、最小、区間の歴史最大を取る Segment Tree Beats です。構造体 `monoid::AddChminChmaxHistory<V>` の速い木で、`V` は 64 bit 以下の符号付き整数、値は絶対値 $2^{61}$ 未満で使います。

定義は core の [monoid/AddChminChmaxHistory](../../../core/algebra/monoid/AddChminChmaxHistory.md) にあります。`SegmentTree<monoid::AddChminChmaxHistory<V>>` で使え、このヘッダを include すると、その中身がこの速い木になります。`ChminChmaxAddHistoryTree<V>` は、同じ中身を `SegmentTree` を通さずに名指しするときの名前です。

```cpp
using M= monoid::AddChminChmaxHistory<long long>;
SegmentTree<M> seg(n, [&](int i) { return M::T(a[i]); });
seg.apply(l, r, M::add(x));    // a[i] += x
seg.apply(l, r, M::chmin(x));  // a[i] = min(a[i], x)
seg.apply(l, r, M::chmax(x));  // a[i] = max(a[i], x)
long long s= seg.prod(l, r).sum;             // .max、.min、.history_max もある
long long h= seg.prod(l, r).history_max;     // 区間の歴史最大
```

口は `size`、`get`、`operator[]`、`prod`、`all_prod`、`apply` です。`SegmentTree(n)` と同じく 0 で埋める形と、値の列からの構築、`init(i)` を渡す構築があります。`apply` に渡す作用は 1 回に 1 つ (add、chmin、chmax のどれか) にしてください。`mul`、`set`、`unsafe_set`、`build()`、`max_right`、`min_left` はまだありません。

## 中身

節は最大と 2 番目の最大、最小と 2 番目の最小、和、歴史最大、最大と最小の個数を持ちます。作用はまだ配っていないものを、最も大きい値の要素 (最大側)、最も小さい値の要素 (最小側)、その間の要素 (真ん中) の 3 組に分けて持ちます。chmin は最大側だけを、chmax は最小側だけを動かせば済む節で止めます。配るときは、子の値が親の作用の始まりの最大側の値と等しいか、最小側の値と等しいかで 3 組のどれに当たるかを決め、その組の履歴を重ねます。

各組の要素は作用の生存期間の間ずっと同じ値で動くので、履歴は組ごとに 1 つの数で足ります。これが、最大値と非最大値で印を分ける規則の代わりです。

計算量は 1 回の `apply` が償却 $O(\log^2 N)$、`prod` が $O(\log N)$ です。節は 12 個の 64 bit の数と 2 つの個数を持つので、普通のセグメント木の 6 倍ほどの記憶を使います。

## 使える問題

- 洛谷 P6242。区間加算、区間 chmin、区間和、区間最大、区間の歴史最大の 5 種類です。
- 洛谷 P4314。区間加算、区間代入、区間最大、区間の歴史最大の 4 種類です。代入は `chmax(z)` と `chmin(z)` の 2 回で表せます。値が z になり、履歴は max(これまで, z) になります。
