---
title: 巻き戻せる union-find
documentation_of: ../../neo/base/ds/set/UndoableUnionFind.hpp
---

合併を巻き戻せる union-find です。経路圧縮をしないので `find` は $O(\log n)$ で、合併した回数だけ履歴を積み、`rollback(t)` で `time()` が $t$ だったときの状態に戻せます。履歴は合併 1 回につき 2 語です。

```cpp
class UndoableUnionFind;
explicit UndoableUnionFind(int n = 0);

int find(int x) const;
bool same(int a, int b) const;
int size(int x) const;
bool unite(int a, int b);  // 合併したら true
int time() const;          // 積んだ履歴の数
void rollback(int t);      // time() が t だったときの状態に戻す
```

合併しなかった `unite` は履歴を積まないので、`time()` は合併の回数です。1 回分だけ戻す `undo()` は持たず、戻す先は `time()` の値で指します。`rollback(t)` の `t` は、今の `time()` 以下にします。

合併は大きさの大きいほうに寄せるので、木の高さは $O(\log n)$ に収まります。経路を縮めないのは、縮めた分を履歴に積むと 1 回の `find` で何語も積むことになるためです。

```cpp
UndoableUnionFind uf(n);
uf.unite(a, b);
int t = uf.time();  // 1
uf.unite(c, d);
uf.rollback(t);     // c と d の合併だけを戻す
```

`time()` と `rollback(t)` を持つので、構造の口 [`Rollbackable`](../../core/util/Rollbackable.md) を満たし、[時間の上のセグ木](../../engine/query/offline_lifetimes.md) に渡せます。ヘッダの末尾で `static_assert` で確かめています。
