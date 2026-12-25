---
title: 巻き戻せる union-find (成分の和)
documentation_of: ../../neo/base/ds/set/UndoableUnionFindSum.hpp
---

[巻き戻せる union-find](UndoableUnionFind.md) に、成分ごとの値の和を持たせたものです。頂点に値を足し、成分の和を答え、`time()` と `rollback(t)` で合併と加算の両方を巻き戻せます。経路圧縮をしないので `find` は $O(\log n)$ です。

```cpp
template <class T = long long> class UndoableUnionFindSum {
  explicit UndoableUnionFindSum(int n = 0);                    // 全頂点の値を T() にする
  explicit UndoableUnionFindSum(const std::vector<T>& init);   // init を各頂点の値にする

  int find(int x) const;
  bool same(int a, int b) const;
  int size(int x) const;
  bool unite(int a, int b);               // 合併したら true
  void add(int v, const T &x);            // v の属する成分の和に x を足す
  T component_sum(int v) const;           // v の属する成分の和
  int time() const;                       // 積んだ履歴の数
  void rollback(int t);                   // time() が t だったときの状態に戻す
};
```

`T` は `+`、`-`、`+=`、`-=` で演算でき、既定構築できる型です。既定は `long long` です。`add(v, x)` は頂点 `v` が属する成分の和に `x` を足します。頂点ごとに値を読む口は持たず、`component_sum(v)` で成分の和を返します。

履歴は合併と加算を 1 本に積み、どちらも 1 回につき 1 増えます。合併しなかった `unite` は履歴を積まないので、`time()` は合併した回数と `add` を呼んだ回数の和です。`rollback(t)` の `t` は、今の `time()` 以下にします。

```cpp
UndoableUnionFindSum<long long> uf({3, 1, 4});
uf.unite(0, 1);
int t = uf.time();           // 1
uf.add(0, 10);               // 成分 {0, 1} の和が 14 になる
uf.component_sum(1);         // 14
uf.rollback(t);              // 加算だけを戻す
uf.component_sum(1);         // 4
```

合併で子になった頂点の値は書き換えません。根の和だけを足し、合併を戻すときは根の和から子の和を引くので、子に残した値がそのまま合併前の成分の和になります。加算は加算したときの根を履歴に積むので、戻すときに `find` をしません。

`time()` と `rollback(t)` を持つので、構造の口 [`Rollbackable`](../../core/util/Rollbackable.md) を満たし、[時間の上のセグ木](../../engine/query/offline_lifetimes.md) に渡せます。ヘッダの末尾で `long long` の実体について `static_assert` で確かめています。Library Checker の dynamic_graph_vertex_add_component_sum のように、辺の追加と削除を寿命つきの要素にして、時間の上のセグ木で頂点への加算と成分和の問いを処理する形で使います。

実装は自分で書きました。参考にした公開の実装は suisen の undo_union_find_component_sum と hitonanode の undo_monoid_unionfind で、コードは写していません。

乱択で愚直解と突き合わせました。頂点 8 個までの `unite`、`add`、`rollback`、問いを混ぜた列 1500 本 (各 60 操作) で、`component_sum`、`size`、`same`、`find` が一致しました。
