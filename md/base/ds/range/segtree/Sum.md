---
title: 和 (monoid::Sum)
documentation_of: ../../../neo/base/ds/range/segtree/Sum.hpp
---

和のモノイド `monoid::Sum<T>` と、それを渡したときの [SegmentTree](../SegmentTree.md) の中身です。口は SegmentTree と同じで、`mul(i, x)` が 1 点の加算になります。

定義は core の [monoid/Sum](../../../core/algebra/monoid/Sum.md) にあります。このヘッダは、その定義を読んだうえで速い木を足すヘッダです。速い木を使うにはこのヘッダを読んでください。

```cpp
SegmentTree<monoid::Sum<long long>> seg(a);
seg.mul(i, x);                 // a[i] += x
long long s= seg.prod(l, r);   // a[l] + ... + a[r - 1]
int r= seg.max_right(l, [&](long long v) { return v <= k; });
```

`T` が 64 bit 以下の整数なら、節を 8 個に広げた接頭辞和の木になります。段 h の表には、塊 (8 個ずつ) の中でその子より前にある子の和を持ちます。先頭から r 個の和は、段ごとに表を 1 つずつ読んで足すだけで済みます。1 点の加算は、段ごとに塊の後ろ側へ AVX2 でまとめて足します。塊の 8 個はキャッシュの 1 行に収まります。値は u64 の桁あふれのまま足して差を `T` に戻すので、`T` の範囲に収まる和は正しく出ます。`get(i)` は、i 番目だけの区間の和で求めます。元の値の配列を別に持つ形は、1 点の加算のたびにその配列も読み書きするので、x64 で 1 割遅くなりました。`max_right` と `min_left` は、段ごとに塊の 8 個の境目の接頭辞和を見て、条件が切り替わる子へ下ります。それ以外の `T` (浮動小数点数など) は二分木の汎用の形になります。

作るときは、段 0 を値から直接書き、上の段だけを塊の合計の短い列 (n / 8 個) から作ります。表はどの項目も書くので、0 で埋めません。値を並べ替えてから載せるときは、並べ替えた列を作らずに `SegmentTree(n, init)` で渡すと、その列を確保して写す分も省けます。

```cpp
// HL 分解の位置の順に頂点の値を載せる
SegmentTree<monoid::Sum<long long>> seg(n, [&](int i) { return a[hld.to_vertex(i)]; });
```

procon-judge の yosupo-vertex-add-subtree-sum は、HL 分解と区間和の木を作るところも測ります。値の列を写してから段を作っていた形と比べると、Xeon 6975P-C の x64-gcc の最大が 38.17 ms から 31.72 ms になりました。

procon-judge の yosupo-point-add-range-sum ($N = Q = 5 \times 10^5$) で、同じ中身の wide8 は EPYC 9V74 の x64-gcc で最大 7.05 ms でした。今の Library の BinaryIndexedTree の 2.5 分の 1、SegmentTree の 5.3 分の 1 です。

## 実装の名前

`SegmentTree<monoid::Sum<V>>` の中身です。`V` が 64 bit 以下の整数 (bool を除く) なら `WideSumTree<V>`、それ以外は [BinarySegmentTree](../SegmentTree.md) が中身になります。`SegmentTree` を通さずに直接使いたいときは、この名前で名指しできます。`WideSumTree<V>` は、型の条件の外の `V` では static_assert で組めません。
