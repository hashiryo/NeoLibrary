---
title: 最小全域有向木 (根から全頂点へ届く)
documentation_of: ../../neo/algo/optimize/spanning/minimum_spanning_arborescence.hpp
---

有向グラフで、根から全頂点へ届く辺の組のうち、重みの和が最小のもの (arborescence、有向全域木) を求めます。

```cpp
template <EdgeRange Es, class Ws> std::pair<std::ranges::range_value_t<Ws>, std::vector<int>>
minimum_spanning_arborescence(int n, const Es& es, const Ws& w, int root);  // 総和は w の要素の型
```

頂点 n 個と、有向辺の並び `es`、辺の番号で引く重みの並び `w`、根 `root` を受けます (`w[i]` が辺 i の重み、辺 i は `es[i]` の `[0]` から `[1]` への有向辺)。`es` の要素は構造化束縛で 2 つの端点に分けられる型なら何でもよく ([EdgeRange](../../../base/core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)、辺の受け方は [global_min_cut](../cut/global_min_cut.md) と同じです。重みは 0 以上で、総和が `w` の要素の型に収まる必要があります。多重辺、自己ループ (使いません)、重み 0 の辺があってもかまいません。`w` の長さが辺の数と違えば assert で止まります。

返すのは `{総和, 選んだ辺の番号の並び}` です。辺の番号は n - 1 個で、根を除く頂点の番号の順に、その頂点へ入る辺の番号が入ります。根から届かない頂点があるときは `{0, {}}` を返します。n が 1 のときも `{0, {}}` です (根だけの木で、選ぶ辺はありません)。

使い方の例です。辺は [辺の列](../../../base/core/graph/EdgeList.md) の `EdgeList` に読み、重みは別の列に積みます。

```cpp
EdgeList g(n);
std::vector<long long> w;
// 辺 (s, d) の重みが c のとき
g.add_edge(s, d), w.push_back(c);
auto [sum, picked] = minimum_spanning_arborescence(n, g.es, w, root);
std::vector<int> parent(n, -1);
for (int e : picked) {
  const auto& [s, d] = g.es[e];
  parent[d] = s;
}
```

## 中身

Chu-Liu/Edmonds の方法です。

1. 根を除く各頂点について、入る辺のうち重みが最小のものを選ぶ。
2. 選んだ辺が閉路を作らなければ、それが最小の有向全域木になる。
3. 閉路ができたら、閉路を 1 つの頂点に縮め、閉路に入る辺の重みから、その辺の行き先の頂点が選んだ辺の重みを引いて、縮めたグラフで 1 から繰り返す。縮めた頂点の入辺を選んだら、閉路の頂点のうち 1 つの選んだ辺をその辺に差し替える。

実装では、頂点ごとの入辺のヒープ (辺の番号を鍵にした skew heap) を持ち、閉路を作る頂点のヒープを併合して、選んだ辺の重みをヒープの全体から引く (遅延) ことで縮約を表します。閉路は [UndoableUnionFind](../../../base/ds/set/UndoableUnionFind.md) に積み、最後に逆順に、閉路を記録したときの `time()` まで `rollback(t)` で戻して、縮めた頂点に選んだ辺を配り直します。1 回の併合と取り出しは $O(\log m)$ の償却で、全体は $O(m \log n)$ です。ヒープと、経路を縮める union-find はヘッダの中 (名前が `minimum_spanning_arborescence_internal` で終わる名前空間) にあります。

今の Library の `minimum_spanning_aborescence` を写したものです。口は、グラフの型 (`Graph`) の代わりに辺の並びを受ける形 (`n, es, w, root`) に変え、綴りを arborescence に直しました。戻り値は同じです。
