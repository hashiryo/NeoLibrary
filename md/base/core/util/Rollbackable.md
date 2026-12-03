---
title: 戻せる構造の判定 (Rollbackable)
documentation_of: ../../neo/base/core/util/Rollbackable.hpp
---

積んだ履歴の数を返す `time()` と、`time()` が t だったときの状態に戻す `rollback(t)` を持つ構造かを見る concept です。

```cpp
template <class S>
concept Rollbackable = requires(S& s, int t) {
  { s.time() } -> std::convertible_to<int>;
  s.rollback(t);
};
```

足す操作は concept に入れません。足し方は使う側の入口にラムダで渡すので、構造は要素の型を知らずに済み、同じ構造を別の要素の型でも使えます。

この口で構造を受けるのは、[時間の上のセグ木](../../engine/query/offline_lifetimes.md) と、[RollbackMo](../../engine/query/RollbackMo.md) の状態を受ける `run(s, add, out)` です。[UndoableUnionFind](../../ds/set/UndoableUnionFind.md) と [UndoablePotentializedUnionFind](../../ds/set/UndoablePotentializedUnionFind.md) が満たします。

`time()` は、足しても状態の変わらない操作 (合併しなかった unite など) では増えなくてかまいません。直前の 1 回を外す `undo()` と違い、時刻で戻すので、呼ぶ側が戻す数を数えずに済みます。
