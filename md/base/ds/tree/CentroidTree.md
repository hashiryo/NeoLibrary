---
title: 点分木
documentation_of: ../../neo/base/ds/tree/CentroidTree.hpp
---

重みつきの木を受け、点分木 (重心木) の親と、各頂点から祖先までの重みつき距離を持つ構造です。木の形は変えません。値や有効・無効の書き換えは、この上に載せる問いの型 ([DynamicTreeNearest](DynamicTreeNearest.md)、[DynamicTreeDistanceSum](DynamicTreeDistanceSum.md)、[DynamicTreeDistanceRangeSum](DynamicTreeDistanceRangeSum.md)) が受けます。

```cpp
template <class W = int> class CentroidTree;
CentroidTree(int n, const std::vector<std::array<int, 3>>& es);  // es は (u, v, w) の並び (0 始まり)
int size() const;
int parent(int c) const;          // 点分木の親 (根は -1)
int child_count(int c) const;     // 点分木の子の数
std::span<const int> children(int c) const;  // 子の並び
int attach(int c) const;          // 成分の取付の辺の相手 (根は -1)
std::span<const int> adjacent(int v) const;        // 原木での v の隣の頂点
std::span<const W> adjacent_weights(int v) const;  // その辺の重み (adjacent(v) と同じ順)
int depth(int v) const;           // 祖先の数 (v 自身を含む)
int ancestor(int v, int i) const; // i 番目の祖先 (0 が v、depth(v) - 1 が根)
W dist(int v, int i) const;       // i 番目の祖先までの重みつき距離
```

```cpp
CentroidTree<int> ct(n, es);
for (int v = 0; v < n; ++v) {
  int c = v;
  for (int i = 0; i < ct.depth(v); ++i, c = ct.parent(c)) f(c, v, ct.dist(v, i));
}
```

`ancestor(v, i)` は `v` から親を `i` 回たどった頂点で、`par` をたどる順と一致します。`depth(v)` は `v` 自身を含む祖先の数です。どの頂点も祖先を $O(\log N)$ 個だけ持ちます。距離は重みの和で、辺の本数ではありません。

`children(c)` は、`c` の成分から `c` を除いたときの各成分の重心です。子の数は原木での `c` の次数以下です。子は CSR (区切りの配列と並びの配列) で持ち、返す範囲はこの木が生きている間だけ有効です ([Tree](Tree.md) の `children` と同じ形です)。

`attach(c)` は、成分 $C_c$ と親の重心をつなぐ原木の辺の、$C_c$ 側の頂点です。親の重心に隣り合う $C_c$ の頂点で、根では -1 です。[DynamicTreeDistanceSum](DynamicTreeDistanceSum.md) の `argmin_sum_distance` が、祖先の殻の向きを前計算するときに使います。

`adjacent(v)` と `adjacent_weights(v)` は、原木での `v` の隣の頂点と、その辺の重みです。同じ長さの並びで、`adjacent(v)` の `i` 番目の辺の重みが `adjacent_weights(v)` の `i` 番目です。森でも使えます。返す範囲はこの木が生きている間だけ有効です。

辺の列は $(u, v, w)$ の並びで、辺の本数は $n - $ 木の数です。森でも受け、木ごとに点分木を作ります。重みは `W` に収まること、距離の和も `W` に収まることを前提にします。足りないときは `W` を `long long` などに広げてください。

構築は $O(N \log N)$、作業領域は $O(N)$ です。祖先の距離の表は、頂点ごとに $\log_2 N + 1$ 個の枠を取り、`W` の平らな配列に詰めます。$N = 10^5$ で `W` が `int` なら 7 MB ほどです。子の並びは、区切りの配列が $n + 1$ 個、並びの配列が $n - $ 根の数 個の `int` で、$N = 10^5$ で 0.8 MB ほどです。取付の辺の相手は頂点ごとに 1 個の `int` で、$N = 10^5$ で 0.4 MB です。

原木の隣接も CSR で残します。区切りの配列が $n + 1$ 個、隣の頂点が辺の本数の 2 倍、重みが辺の本数の 2 倍です。$N = 10^5$、辺 $N - 1$ 本、`W` が `int` なら、常に確保したまま残る分が 2.0 MB 増えます (道でも乱択木でも同じです)。構築のピークは変わりません。前の版も構築の間だけ同じ隣接を作っていたためです。

## 中身

重心分解を再帰せずに回します。成分を幅優先で集めて部分木の大きさを出し、どの隣を切っても残りが半分以下になる頂点を重心にします。そのあと重心からの幅優先で成分の頂点までの重みつき距離を出し、各頂点の祖先の列に積みます。祖先の列は根から手前への順に積まれるので、最後に頂点ごとに反転します。点分木の親は、成分を切り出したときの重心です。

距離は木の上の道の和なので、幅優先の親をたどる道がそのまま最短の道になります。
