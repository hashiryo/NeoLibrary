---
title: 最小・最大 (monoid::Min、monoid::Max)
documentation_of: ../../../neo/base/ds/range/segtree/Min.hpp
---

最小のモノイド `monoid::Min<T>`、最大のモノイド `monoid::Max<T>` と、それを渡したときの [SegmentTree](../SegmentTree.md) の中身です。口は SegmentTree と同じです。どちらも可換の印 (`commute`) と冪等の印 (`idempotent`、$\mathrm{op}(a, a) = a$) を名乗ります。[StaticRangeProduct](../StaticRangeProduct.md) に渡すと、32 bit の値は RangeMin の道に、それ以外は冪等の道 (BlockSparseTable) に選ばれます。

定義は core の [monoid/Min](../../../core/algebra/monoid/Min.md) にあります。このヘッダは、その定義を読んだうえで速い木を足すヘッダです。速い木を使うにはこのヘッダを読んでください。

```cpp
SegmentTree<monoid::Min<long long>> seg(a);
seg.set(i, x);                  // a[i] = x
seg.mul(i, x);                  // a[i] = min(a[i], x)
long long m= seg.prod(l, r);    // min(a[l], ..., a[r - 1])
int r= seg.max_right(l, [&](long long v) { return v >= k; });
int r2= seg.max_right(l, Ge<long long>{k});  // 同じ答えを、段ごとに 16 個の子を AVX2 で比べて出す
```

`T` が 64 bit 以下の符号付き整数なら、子を 16 個持つ木になります。段 h ≥ 1 の塊は、子 16 個ぶんの最小を並べて持ちます ([monoid::AddMin](AddMin.md) の木から加算の量を除いた形)。1 点の代入は葉を書き換え、段ごとに子の塊の 16 個の最小を AVX2 (x86。ほかは SIMDe で同じ道) で取り直し、親の値が変わらなくなった段で止めます。`mul` は値がよくなる向きにしか動かないので、子を読み直さずに上へ min を取るだけで済みます。区間の最小は、l と r - 1 が同じ子にある間は下り、分かれたら左右の道を下りて、全部掛かるレーンの最小を比べます。`T` が 32 bit 以下 (int など) なら値を i32 で持ち、16 個の塊がキャッシュの 1 行 (64 byte) に収まって、AVX2 の 1 回で 8 レーンを比べます。値が int に収まるなら、`long long` より `int` で渡す方が速く動きます。それ以外の `T` は二分木の汎用の形になります。

`max_right` と `min_left` には、形の決まった述語 [Ge](../../../core/util/predicate.md) も渡せます。最小の木は `Ge` (値が x 以上) を受けると、最小を貯めずに子の値をそのまま x と比べられるので、段ごとに 16 個の子を AVX2 の 1 回の比較と movemask で見て、外れる子へ下ります。`max_right(l, Ge<T>{x})` は上のラムダと同じで、最初に a[i] < x になる位置を返します。最大の木 (`monoid::Max`) は `Le` (値が x 以下) を受けて、同じ形で動きます。述語の値の型は、木の値の型に収まる符号付き整数 (木が `long long` なら `Ge<long long>` か `Ge<int>`) にしてください。

## 実装の名前

`SegmentTree<monoid::Min<V>>` と `SegmentTree<monoid::Max<V>>` の中身です。`V` が 64 bit 以下の符号付き整数なら最小が `WideMinTree<V>`、最大が `WideMaxTree<V>`、それ以外は [BinarySegmentTree](../SegmentTree.md) が中身になります。`SegmentTree` を通さずに直接使いたいときは、この名前で名指しできます。`WideMinTree<V>` と `WideMaxTree<V>` は、型の条件の外の `V` では static_assert で組めません。
