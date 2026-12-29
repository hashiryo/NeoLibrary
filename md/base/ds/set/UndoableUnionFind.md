---
title: 巻き戻せる union-find
documentation_of: ../../neo/base/ds/set/UndoableUnionFind.hpp
---

合併を巻き戻せる union-find です。経路圧縮をしないので `find` は $O(\log n)$ で、操作した回数だけ履歴を積み、`rollback(t)` で `time()` が $t$ だったときの状態に戻せます。型の引数を渡すと、頂点に値を持たせて成分の和も答えます。

```cpp
template <class T = void> class UndoableUnionFind;
explicit UndoableUnionFind(int n = 0);                     // 和を持つ版は、全頂点の値を T() にする
explicit UndoableUnionFind(const std::vector<T>& init);    // 和を持つ版だけ。init を各頂点の値にする

int find(int x) const;
bool same(int a, int b) const;
int size(int x) const;
bool unite(int a, int b);        // 合併したら true
int time() const;                // 積んだ履歴の数
void rollback(int t);            // time() が t だったときの状態に戻す

// 和を持つ版 (T を渡したとき) だけ
void add(int v, const T& x);     // v の属する成分の和に x を足す
T component_sum(int v) const;    // v の属する成分の和
```

和が要らないときは、変数の宣言なら `UndoableUnionFind uf(n);` と書けます。メンバや引数のように型を書く所では `UndoableUnionFind<>` と書きます。和を持つ版は `UndoableUnionFind<long long>` のように値の型を渡します。`T` は `+`、`-`、`+=`、`-=` で演算でき、既定構築できる型です。頂点ごとに値を読む口は持たず、`component_sum(v)` で成分の和を返します。

合併しなかった `unite` は履歴を積まないので、和を持たない版の `time()` は合併の回数です。和を持つ版は合併と加算を 1 本の履歴に積むので、合併した回数と `add` を呼んだ回数の和です。1 回分だけ戻す `undo()` は持たず、戻す先は `time()` の値で指します。`rollback(t)` の `t` は、今の `time()` 以下にします。

合併は大きさの大きいほうに寄せるので、木の高さは $O(\log n)$ に収まります。経路を縮めないのは、縮めた分を履歴に積むと 1 回の `find` で何語も積むことになるためです。

```cpp
UndoableUnionFind uf(n);
uf.unite(a, b);
int t = uf.time();  // 1
uf.unite(c, d);
uf.rollback(t);     // c と d の合併だけを戻す
```

```cpp
UndoableUnionFind<long long> uf({3, 1, 4});
uf.unite(0, 1);
int t = uf.time();           // 1
uf.add(0, 10);               // 成分 {0, 1} の和が 14 になる
uf.component_sum(1);         // 14
uf.rollback(t);              // 加算だけを戻す
uf.component_sum(1);         // 4
```

`time()` と `rollback(t)` を持つので、構造の口 [`Rollbackable`](../../core/util/Rollbackable.md) を満たし、[時間の上のセグ木](../../engine/query/offline_lifetimes.md) に渡せます。ヘッダの末尾で `UndoableUnionFind<>` と `UndoableUnionFind<long long>` について `static_assert` で確かめています。

## 中身

和を持たない版の履歴は {子, 合併前の親の欄} の 2 語です。和を持つ版は、合併で子になった頂点の値は書き換えず、根の和だけを足します。合併を戻すときは根の和から子の和を引くので、子に残した値がそのまま合併前の成分の和になります。加算は加算したときの根を履歴に積むので、戻すときに `find` をしません。

Library Checker の dynamic_graph_vertex_add_component_sum のように、辺の追加と削除を寿命つきの要素にして、時間の上のセグ木で頂点への加算と成分和の問いを処理する形で使います。

和を持つ版の実装は自分で書きました。参考にした公開の実装は suisen の undo_union_find_component_sum と hitonanode の undo_monoid_unionfind で、コードは写していません。乱択で愚直解と突き合わせました。頂点 8 個までの `unite`、`add`、`rollback`、問いを混ぜた列 1500 本 (各 60 操作) で、`component_sum`、`size`、`same`、`find` が一致しました。
