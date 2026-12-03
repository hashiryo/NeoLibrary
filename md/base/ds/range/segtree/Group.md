---
title: 可換な群の木 (WideGroupTree)
documentation_of: ../../../neo/base/ds/range/segtree/Group.hpp
---

`inv` (逆元) と `commute` (可換の印) を持つ可換な群の `M` を渡したときの [SegmentTree](../SegmentTree) の中身です。口は SegmentTree と同じで、`mul(i, x)` が 1 点の積み込み (`a[i] = op(a[i], x)`) になります。

```cpp
struct SumGroup {
 using T= long long;
 using commute= void;
 static constexpr T ti() { return 0; }
 static constexpr T op(T a, T b) { return a + b; }
 static constexpr T inv(T a) { return -a; }
};
SegmentTree<SumGroup> seg(a);
seg.mul(i, x);                       // a[i] += x
seg.set(i, x);                       // a[i] = x
long long s= seg.prod(l, r);         // a[l] + ... + a[r - 1]
int r= seg.max_right(l, [&](long long v) { return v < k; });
```

## 選ばれる条件

`SegmentTree<M>` は、`M` が次のすべてを満たすときにこの木を使います (`segtree_group_internal::use_wide_group<M>`)。

- モノイド (`using T`、`ti()`、`op`) で、`static T inv(T a)` を持つ
- `using commute= void;` を名乗る (可換であることの印)
- 作用 (`using E`、`mp`、`cp`) を持たない
- `M::T` が浮動小数点の型でない

浮動小数点の型を外すのは、接頭辞の差を取ると桁が落ちるためです。`monoid::Additive<PlusTimes<double>>` も `inv` と `commute` を持つので、外さないと二分木から接頭辞の差に変わって、`0.1 + 0.2` のような値で答えが変わります。

可換でない群も二分木のままです。1 点の積み込みは、段ごとに、その位置を含む塊の中の接頭辞へ `x` を掛けます。接頭辞の後ろから `x` を掛けても「その位置を含む接頭辞」になるのは、`op` が可換なときだけです。

## 仕組み

段 h の表の f 番目には、f と同じ塊 (8 個ずつ) の中で f より前にある子の積を持ちます。先頭から r 個の積は、段ごとに表の (r >> 3h) 番目を 1 つずつ掛けるだけで出ます。区間 `[l, r)` の積は、`[0, l)` の積の逆元と `[0, r)` の積を掛けて出します。1 点の積み込みは、段ごとに塊の後ろ側の接頭辞へ `x` を掛けます。区間の積は段の数 (およそ log_8 n) だけ `op` を呼び、1 点の積み込みと `set` は段ごとに塊の 8 個を掛けます。`max_right` と `min_left` は、段ごとに塊の中の 8 個の境目の積を見て、条件が切り替わる子へ下ります。

値を `M::T` のまま持ち、積は `M::op`、差は `M::inv` で出します。途中の積が `T` の範囲を超えると、`M::op` の桁あふれのままになります (符号付きの足し算なら未定義)。答えが `T` の範囲に収まるのは、途中の積も `T` に収まるときだけです。[monoid::Sum の接頭辞和の木](Sum) は u64 の桁あふれのまま足して差で戻すので、この点の扱いが違います。

既定で作った (構築子を呼んでいない) 木に問いを投げないでください。段の数を 0 のまま `max_right` を呼ぶと返ってきません (Sum の接頭辞和の木と同じです)。

## 実装の名前

`SegmentTree<M>` が上の条件の `M` を受けたときの中身です。`SegmentTree` を通さずに直接使いたいときは、`WideGroupTree<M>` で名指しできます。条件の外の `M` では static_assert で組めません。
