---
title: 区間代入 (monoid::AssignSum、monoid::AssignMin、monoid::AssignMax)
documentation_of: ../../neo/base/ds/range/segtree/assign.hpp
---

区間代入の 3 つの構造体と、それを渡したときの [SegmentTree](../SegmentTree.md) の中身です。`monoid::AssignSum<T>` は区間和、`monoid::AssignMin<T>` は区間最小、`monoid::AssignMax<T>` は区間最大を取ります。口は SegmentTree と同じで、`apply(l, r, x)` が区間の代入です。

定義は core の [monoid/assign](../../../core/algebra/monoid/assign.md) にあります。このヘッダは、その定義を読んだうえで速い木を足すヘッダです。速い木を使うにはこのヘッダを読んでください。

```cpp
SegmentTree<monoid::AssignMin<long long>> seg(a);
seg.apply(l, r, x);              // a[l..r) = x
long long m= seg.prod(l, r);     // min(a[l], ..., a[r - 1])
int r= seg.max_right(l, Ge<long long>{x});  // 最小の i >= l で a[i] < x
```

`AssignMin` と `AssignMax` は、最小と最大が冪等 ($\mathrm{op}(a, a) = a$) なので `using idempotent = void;` を名乗ります。この印を見て、[StaticRangeProduct](../StaticRangeProduct.md) は 2 つを塊の SparseTable (BlockSparseTable) の道に選びます。

`T` が 64 bit 以下の符号付き整数なら、子を 16 個持つ遅延セグ木になります。段 h ≥ 1 の塊は、子 16 個ぶんの値 (和か最小か最大) と、まだ配っていない代入を並べて持ちます。代入が無いことを表す印に、和と `AssignMin` では持つ型の最小、`AssignMax` では持つ型の最大を使うので、その値は代入できません。`AssignMin` と `AssignMax` の単位元 `ti()` は代入できるので、範囲を空に戻せます。`AssignMin` と `AssignMax` で `T` が 32 bit 以下 (int など) なら値と代入を i32 で持ち、16 個の塊が 64 byte に収まります。値が int に収まるなら `int` で渡す方が速く動きます。和は 64 bit で持ちます。区間の代入は、根から両端の道を配り、下から全部掛かるレーンの値と代入を AVX2 (x86。ほかは SIMDe で同じ道) でまとめて書き、両端の道の値を子の 16 個から取り直します。代入は上の段ほど新しく、子の部分木全体を同じ値にします。そのため区間の取得と 1 点の取得は、道の途中で代入の残った子に当たれば、その値 (和なら値と個数の積) を返して下りずに済みます。`max_right` と `min_left` は、根から $l$ ($r - 1$) を含む節を下り、右 (左) の兄弟を順に見る $\mathrm{O}(\log n)$ です。代入の残った節は部分木が一定なので、最小と最大はその節の先頭か末尾で答えが決まり、和は接頭辞の和が値と長さの積になるので、その中を二分探索で決めます。それ以外の `T` は二分木の汎用の形になります。

`max_right` と `min_left` には、形の決まった述語 [Ge](../../../core/util/predicate.md) も渡せます。`AssignMin` は `Ge` (値が x 以上)、`AssignMax` は `Le` (値が x 以下) を受けて、根から $l$ ($r - 1$) を含む節を下りる道の途中で、段ごとに 16 個の子を AVX2 の 1 回の比較と movemask で見ます。代入の残った節は部分木が一定なので、その節に当たったら先頭か末尾で答えが決まります。述語の値の型は、木の値の型に収まる符号付き整数 (木が `long long` なら `Ge<long long>` か `Ge<int>`) にしてください。和 (`AssignSum`) の「和が k 以下」を受ける形は、まだありません。

procon-judge に自作の 2 問を置いて測りました。self-segtree-range-assign-range-min と self-segtree-range-assign-range-sum で、どちらも $N = Q = 5 \times 10^5$ です。手元の M2 では、どちらも今の Library の SegmentTree の 2.3 倍の速さでした。

## 実装の名前

`SegmentTree<monoid::AssignSum<V>>`、`SegmentTree<monoid::AssignMin<V>>`、`SegmentTree<monoid::AssignMax<V>>` の中身です。`V` が 64 bit 以下の符号付き整数なら、順に `WideAssignSumTree<V>`、`WideAssignMinTree<V>`、`WideAssignMaxTree<V>` が中身になります。それ以外は [BinarySegmentTree](../SegmentTree.md) です。`SegmentTree` を通さずに直接使いたいときは、この名前で名指しできます。`WideAssignSumTree<V>`、`WideAssignMinTree<V>`、`WideAssignMaxTree<V>` は、型の条件の外の `V` では static_assert で組めません。
