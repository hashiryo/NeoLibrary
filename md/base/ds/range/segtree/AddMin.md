---
title: 区間加算と区間最小・最大 (monoid::AddMin、monoid::AddMax)
documentation_of: ../../../neo/base/ds/range/segtree/AddMin.hpp
---

区間加算と区間最小の `monoid::AddMin<T>`、区間加算と区間最大の `monoid::AddMax<T>` と、それを渡したときの [SegmentTree](../SegmentTree.md) の中身です。口は SegmentTree と同じで、`apply(l, r, x)` が区間の加算です。

定義は core の [monoid/AddMin](../../../core/algebra/monoid/AddMin.md) にあります。このヘッダは、その定義を読んだうえで速い木を足すヘッダです。速い木を使うにはこのヘッダを読んでください。

```cpp
SegmentTree<monoid::AddMin<long long>> seg(a);
seg.apply(l, r, x);              // a[l..r) += x
long long m= seg.prod(l, r);     // min(a[l], ..., a[r - 1])
int r= seg.max_right(l, [&](long long v) { return v >= k; });
int r2= seg.max_right(l, Ge<long long>{k});  // 同じ答えを、塊ごとに足した量を戻して比べる
```

`T` が 64 bit 以下の符号付き整数なら、子を 16 個持つ、作用を子へ配らない木になります。段 h ≥ 1 の塊は、子の部分木全体に足した量 t と、子の最小に t を足した s を子 16 個ぶん並べて持ちます。加算は最小と可換なので配らずに済みます。区間の加算は、下から全部掛かるレーンの s と t に AVX2 (x86。ほかは SIMDe で同じ道) でまとめて足し、両端の道の s を取り直します。区間の最小は、l と r - 1 が同じ子にある間は t を足しながら下ります。分かれたら左右の道を下りて、全部掛かるレーンの最小にそこまでの t を足して比べます。値は i64 で持ちます。`max_right` と `min_left` は、端から塊を広げて最小を集め、条件が崩れる子へ下ります。それ以外の `T` は二分木の汎用の形になります。

足した量は配らずに塊に残るので、区間に足した量の累計 (あとで `set` で値を書き直しても残ります) と値の絶対値の和が $2^{62}$ を超えると、値が範囲の中でも大小の比べを誤ることがあります ($10^{18}$ の加算を何度も重ねる使い方など)。そのような使い方では、加算を子へ配る [BinarySegmentTree](../SegmentTree.md) を直に使ってください。`V` が 32 bit 以下の型なら中身は 64 bit なので、この制限はありません。

`max_right` と `min_left` には、形の決まった述語 [Ge](../../../core/util/predicate.md) も渡せます。`AddMin` は `Ge` (値が x 以上)、`AddMax` は `Le` (値が x 以下) を受けて、道の上で足した量を引いた境目で、段ごとに 16 個の子を AVX2 の 1 回の比較と movemask で見ます。境目が i64 に収まらないほど極端な x でも、すべての値が外れるか 1 つも外れないかで決めるので、あふれて違う答えにはなりません。述語の値の型は、木の値の型に収まる符号付き整数 (木が `long long` なら `Ge<long long>` か `Ge<int>`) にしてください。

`SegmentTree(n)` で作った要素は、単位元 (`AddMin` なら `T` の最大、`AddMax` なら最小) から始まります。単位元のままの要素に加算を当てると値が `T` の範囲を出ることがあるので、その要素を `set` するまでは、それを含む区間の答えを使わないでください。`set` したあとは正しく扱います。無限大の要素を残したまま問うときは、加算の合計を足しても `T` の範囲に収まる大きさの値で初期化します。

procon-judge の yosupo-range-add-range-min ($N = Q = 5 \times 10^5$) で測ると、同じ中身の wide3 は最大 21.97 ms でした。今の Library の SegmentTree の 10.4 分の 1 です (EPYC 9V45 の x64-gcc)。

## 実装の名前

`SegmentTree<monoid::AddMin<V>>` と `SegmentTree<monoid::AddMax<V>>` の中身です。`V` が 64 bit 以下の符号付き整数なら最小が `WideAddMinTree<V>`、最大が `WideAddMaxTree<V>`、それ以外は [BinarySegmentTree](../SegmentTree.md) が中身になります。`SegmentTree` を通さずに直接使いたいときは、この名前で名指しできます。`WideAddMinTree<V>` と `WideAddMaxTree<V>` は、型の条件の外の `V` では static_assert で組めません。
