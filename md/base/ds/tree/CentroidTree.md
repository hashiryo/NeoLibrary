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

辺の列は $(u, v, w)$ の並びで、辺の本数は $n - $ 木の数です。森でも受け、木ごとに点分木を作ります。重みは `W` に収まること、距離の和も `W` に収まることを前提にします。足りないときは `W` を `long long` などに広げてください。

構築は $O(N \log N)$、作業領域は $O(N)$ です。祖先の距離の表は、頂点ごとに $\log_2 N + 1$ 個の枠を取り、`W` の平らな配列に詰めます。$N = 10^5$ で `W` が `int` なら 7 MB ほどです。

## 中身

重心分解を再帰せずに回します。成分を幅優先で集めて部分木の大きさを出し、どの隣を切っても残りが半分以下になる頂点を重心にします。そのあと重心からの幅優先で成分の頂点までの重みつき距離を出し、各頂点の祖先の列に積みます。祖先の列は根から手前への順に積まれるので、最後に頂点ごとに反転します。点分木の親は、成分を切り出したときの重心です。

距離は木の上の道の和なので、幅優先の親をたどる道がそのまま最短の道になります。
