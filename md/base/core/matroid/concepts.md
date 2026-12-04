---
title: マトロイドの型の判定
documentation_of: ../../../neo/base/core/matroid/concepts.hpp
---

マトロイドの型が持つ操作の判定です。[マトロイドの交差](../../../algo/optimize/matroid/matroid_intersection.md) などの算法が、渡された型の持つ操作を見て、持っている操作だけを使う道を選ぶのに使います。

```cpp
template <class M> concept Independence;  // size()、build(I)、can_add(x)
template <class M> concept Exchange;      // Independence と can_exchange(y, x)
template <class M> concept Circuit;       // Independence と circuit(x, f)
template <class M> concept Incremental;   // Independence と add(x)
template <class M> concept Decremental;   // Independence と erase(x)
template <class M> concept Updatable;     // Incremental と Decremental
```

| 名前 | 要る操作 | 意味 |
| --- | --- | --- |
| Independence | `size()`、`build(I)`、`can_add(x)` | 台集合の大きさと、独立集合 I に要素を足せるかの判定。どの型も持ちます |
| Exchange | `can_exchange(y, x)` | I から y を抜いて x を足すと独立か。2 引数の判定を $O(1)$ で書ける型が持ちます |
| Circuit | `circuit(x, f)` | I + x のただ 1 つの閉路を列挙します。閉路をまとめて答えられる型が持ちます |
| Incremental | `add(x)` | 独立と分かっている要素を、中の構造を作り直さずに足します。足したあと次の `build` まで `can_add` だけを正しく保ちます |
| Decremental | `erase(x)` | I に入っている要素を、中の構造を作り直さずに外します。外したあと `can_add`、`can_exchange`、`circuit` はそのまま正しいです |
| Updatable | `add(x)` と `erase(x)` | どちらのあとも、次の `build` を待たずに `can_add`、`can_exchange`、`circuit` が正しい型が持ちます。`Incremental` の約束より強いので、`add` が `can_add` だけを保つ型は名乗れません |

名前は、代数の構造の判定 ([concepts](../algebra/concepts.md) の Monoid、Group、Commutative) と同じく、性質の名前を並べた形にしています。マトロイドの用語の base (基) は、算法の土台と紛れるので使っていません。`Add` は、遅延セグメント木の作用に `struct Add` と付ける提出が多く、その提出がこのヘッダを読むと名前がぶつかって CE になるので避けています。

判定は呼ぶ式で書いています。`circuit` は template なので、[concepts](../algebra/concepts.md) の `&M::op` の形 (名前が 1 つの関数に決まることを見る) は使えません。

`add` と `erase` を混ぜて呼ぶときの約束は、型がどちらを名乗るかで決まります。

- `Incremental` だけの型は、`add` のあと次の `build` まで `can_add` しか正しくないので、`add` のあとに `erase` や `can_exchange`、`circuit` は呼べません。
- `Updatable` の型は、`add` と `erase` をどの順に混ぜても、どの判定もそのまま正しいです。算法は、両方の型が `Updatable` のときだけ、増加路 1 本ごとの `build` を省く道を通ります。

`GraphicMatroid` と `PartitionMatroid` が `Updatable` です (2026-12-04 に、`add` を「次の `build` まで `can_add` だけ」から「そのまま全部正しい」に強めました)。`XorMatroid` は `add` だけを持ち、`erase` は持ちません。`TransversalMatroid` と `CographicMatroid` はどちらも持ちません。
