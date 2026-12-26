---
title: 区間加算と区間和 (monoid::AddSum)
documentation_of: ../../../neo/base/ds/range/segtree/AddSum.hpp
---

区間加算と区間和の `monoid::AddSum<T>` と、それを渡したときの [SegmentTree](../SegmentTree.md) の中身です。口は SegmentTree と同じで、`apply(l, r, x)` が区間の加算です。

定義は core の [monoid/AddSum](../../../core/algebra/monoid/AddSum.md) にあります。このヘッダは、その定義を読んだうえで速い木を足すヘッダです。速い木を使うにはこのヘッダを読んでください。

```cpp
SegmentTree<monoid::AddSum<long long>> seg(a);
seg.apply(l, r, x);              // a[l..r) += x
long long s= seg.prod(l, r);     // a[l] + ... + a[r - 1]
```

`T` が 64 bit 以下の整数か、法が 32 bit に収まる剰余の型 ([ZMod](../../../core/algebra/ZMod.md) など) なら、区間加算は、差分の配列 $d$ の 2 点の加算 ($d_l \mathrel{+}= x$、$d_r \mathrel{-}= x$) と見ます。中身は、[monoid::Sum](Sum.md) と同じ 8 分木の接頭辞和を 2 本持つ形です。$a_0 + \cdots + a_{p-1}$ は $S_p + p B_1 - B_2$ で出します。$S_p$ は初めの値の接頭辞和、$B_1 = \sum_{j<p} d_j$、$B_2 = \sum_{j<p} j d_j$ で、BIT を 2 本使う定番の形と同じです。区間の和は、2 つの接頭辞の 4 本の和を同じループで読みます。区間の加算は 2 本の木に 2 点ずつ足します。整数の値は u64 の桁あふれのまま計算し、差を `T` に戻すので、`T` の範囲に収まる和は正しく出ます。剰余の型では、木に 0 以上法以下の代表値をそのまま足していき、読むときに余りを取ります。$2^{32}$ 回足しても u64 に収まります。`max_right` と `min_left` は、2 本の木の累積を根から下りながら各境目 (8 分木のレーンの先頭) で接頭辞の和を出して $\mathrm{O}(\log n)$ で決めます。それ以外の `T` は二分木の汎用の形になります。

区間加算と区間和は、遅延セグ木で書くより BIT を 2 本使う形がずっと速い問題です。procon-judge の self-segtree-range-add-range-sum ($N = Q = 5 \times 10^5$) では、手元の M2 で 5 倍の差がありました。`ZMod` でも同じ木に載るので速く、`ZMod` の区間加算と区間和で解く AtCoder の ABC234 G は、EPYC 9V45 の x64-gcc で最大 41 ms です (BIT を 2 本使う今の Library の提出は 112 ms)。

## 実装の名前

`SegmentTree<monoid::AddSum<V>>` の中身です。`V` が 64 bit 以下の整数 (bool を除く) か、法が 32 bit に収まる剰余の型なら `WideAddSumTree<V>`、それ以外は [BinarySegmentTree](../SegmentTree.md) が中身になります。`SegmentTree` を通さずに直接使いたいときは、この名前で名指しできます。`WideAddSumTree<V>` は、型の条件の外の `V` では static_assert で組めません。
