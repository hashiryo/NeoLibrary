---
title: 巻き戻せるポテンシャル付き union-find
documentation_of: ../../neo/base/ds/set/UndoablePotentializedUnionFind.hpp
---

[ポテンシャル付き union-find](PotentializedUnionFind.md) と同じく群 $G$ の値の制約を扱い、合併を巻き戻せます。経路圧縮をしないので `find` は $O(\log n)$ で、履歴は合併 1 回につき 2 語です。

```cpp
template <class G> class UndoablePotentializedUnionFind;
using T = typename GroupOf<G>::type::T;
explicit UndoablePotentializedUnionFind(int n = 0);

int find(int u) const;
bool same(int u, int v) const;
int size(int u) const;
T potential(int u) const;                 // g(根)^-1 g(u)
int unite(int u, int v, const T &w);      // 0: 合併した、1: 同じ成分で成り立っていた、2: 矛盾した
std::optional<T> diff(int u, int v) const;  // 同じ成分なら g(v)^-1 g(u)、違えば std::nullopt
int time() const;                         // 積んだ履歴の数
void rollback(int t);                     // time() が t だったときの状態に戻す
```

群 `G` の受け方は [ポテンシャル付き union-find](PotentializedUnionFind.md) と同じです。`using T` を持つ struct を渡すと群そのもの、`T` という名前の型を持たない型 (`long long`、`ZMod` など) を渡すと加法の群として読みます。`bool` は xor の群です (読み替えは [structure](../../core/algebra/structure.md) の `GroupOf`)。`unite(u, v, w)` は $g(u) = g(v) \cdot w$ を課し、戻り値は成分が違えば `0`、同じ成分で成り立っていれば `1`、矛盾すれば `2` です。

```cpp
struct XorGroup {
 using T = unsigned char;
 static T ti() { return 0; }
 static T op(const T &a, const T &b) { return a ^ b; }
 static T inv(const T &a) { return a; }
};
UndoablePotentializedUnionFind<XorGroup> uf(n);
uf.unite(0, 1, 1);
int t = uf.time();  // 1
uf.unite(1, 2, 1);
uf.rollback(t);     // 1 と 2 の合併だけを戻す
```

履歴に積むのは {子, 合併前の親} の 2 語だけで、合併前の重みは積みません。合併する子は根なので、戻したあとにその頂点は根に戻り、重みを読む所がありません。次に子として使うときに重みを書き直すので、戻さなくてかまいません。`rollback(t)` の `t` は、今の `time()` 以下にします。

`time()` と `rollback(t)` を持つので、構造の口 [`Rollbackable`](../../core/util/Rollbackable.md) を満たし、[時間の上のセグ木](../../engine/query/offline_lifetimes.md) に渡せます。口の形は群 `G` によらないので、ヘッダの末尾で `long long`（加法の群）の 1 つの実体について `static_assert` で確かめています。
