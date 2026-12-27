---
title: 木の骨格
documentation_of: ../../neo/base/ds/tree/Tree.hpp
---

根付き木 (森でもよい) を配列に落とす骨格です。頂点を、重い子を先にした行きがけ順の位置に並べます。道は $O(\log N)$ 個の位置の区間に、部分木は 1 つの区間になります。データ構造は持たず、上に載せるのはセグメント木でも Fenwick 木でもかまいません。

```cpp
Tree();  // 空
template <EdgeRange Es>
Tree(int n, const Es& edges, int root = 0);   // 無向の辺の列から (森もよい)
explicit Tree(const std::vector<int>& par);   // 親の列から (根は par[v] < 0)
std::size_t size() const;
int to_seq(int v) const;     // 頂点 v の位置
int to_vertex(int i) const;  // 位置 i の頂点
int parent(int v) const;     // 根なら -1
int depth(int v) const;
int head(int v) const;       // v を含む鎖の先頭の頂点
int root(int v) const;       // v を含む木の根
bool connected(int u, int v) const;
bool in_subtree(int u, int v) const;       // u が v の部分木にあるか
int subtree_size(int v) const;
std::pair<int, int> subtree(int v) const;  // v の部分木の位置の半開区間 [l, r)
int child_count(int v) const;
std::span<const int> children(int v) const;  // 子の列 (位置の順。先頭は重い子)
int heavy_child(int v) const;                // 部分木が最大の子。無ければ -1
int lca(int u, int v) const;
int la(int v, int k) const;           // v の k 個上の祖先 (0 <= k <= depth(v))
int jump(int u, int v, int k) const;  // u から v への道の k 番目 (u が 0 番目) の頂点。無ければ -1
int dist(int u, int v) const;
template <class F> void path(int u, int v, const F& f, bool edge = false) const;
Tree::SubtreeRange subtree(int v, int root) const;  // 根を root にしたときの v の部分木 (下の節)
```

辺の列から作るときは、root を含む木を root を根にして位置 0 から置きます。ほかの木の根は決めません。辺の列は、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。親の列から作るときは、番号の小さい根の木から順に位置を配ります。作るのは $O(N)$、`lca` と `path` は $O(\log N)$ です。`children` は初めて呼んだときだけ $O(N)$ で、そのあとと `heavy_child` は $O(1)$ です。

`children(v)` は子の CSR の範囲を返します。子は位置の順に並ぶので、先頭が重い子です。CSR は初めて `children` か `child_count` を呼んだときに組み、返す範囲はこの木が生きている間だけ有効です。`heavy_child(v)` は位置のすぐ次に置かれた頂点で、部分木が最大の子です。CSR を組まずに答えます。

`path(u, v, f, edge)` は、u から v への道を位置の閉区間に分け、道の順に `f(l, r)` を呼びます。u から lca へ上る区間は `l > r` で、位置 l から r へ向かいます。lca から v へ下りる区間は `l <= r` です。`edge` が真なら lca を除きます (辺の値を子の頂点に置く使い方)。

## 根を変えた部分木

`subtree(v, root)` は、root を根にしたときの v の部分木を、位置の区間 1 つか 2 つで返します。返り値は範囲 for で回せます。

```cpp
for (auto [l, r] : t.subtree(v, root)) f(l, r);
```

- root が v の部分木の外 (別の木も含む) なら、v の部分木の 1 区間です。
- root が v の真の子孫なら、v を含む木の全体から、v から root へ向かう子 c の部分木を除いた 2 区間です。c の部分木が位置の最後にあるときは後ろの区間が空になるので、1 区間になります。
- root が v 自身のときは、v を含む木の全体の 1 区間です。

計算量は $O(\log N)$ です。根を変えながらの部分木への加算と和は、位置ごとの値を [SegmentTree](../range/SegmentTree.md) に置き、この区間ごとに `apply` と `prod` を呼べば解けます (LOJ 139)。

## 森

`Tree` は森を受けます。木ごとに位置が連続するので、`root(v)` で v を含む木の根が分かります。`lca` は、別の木の 2 頂点には −1 を返します ([LCA](LCA.md) も同じです)。`la`、`jump`、`dist`、`path`、`subtree(v, root)` は同じ木 (または root が v の部分木の外) の頂点で使います。[PathProduct](PathProduct.md) はこの前提を `assert` で確かめます。

## 辺の値

骨格は辺の番号を持ちません。辺に値があるときは、子の頂点に載せます。道の問いでは `path` の `edge` 引数で lca を除きます。部分木の和で辺の値を使うときは、区間に頂点 v が入るので、v の値を引くか、v の子から始めてください。

## 中身

作るときは、子が親より前に来る順を作ってから、その順で部分木の大きさと重い子を決め、逆順で位置を配ります。無向の辺からは隣接を組みません。頂点ごとに次数と隣の番号の xor を持ち、次数 1 の頂点を葉から剥がします (剥がすときの xor が親)。親の列からは、$p_i < i$ (根が 0) かを分岐の無い 1 回の走査で確かめ、そうなら番号の大きい順をそのまま使います。そうでなければ、子の CSR を組んで根から BFS します。子の CSR は、初めて `children` か `child_count` を呼んだときに組みます。組まない問題は、確保も組み立てもしません。

位置ごとに、鎖の先頭の位置と先頭の親の位置を 8 byte の組で持ちます。`lca` と `path` は、鎖を 1 本上がるたびにこの組を 1 つ読むだけです。配列は 1 つの領域にまとめ、1 MB 以上なら 2 MB 境界に置いて huge page を頼みます (Linux のみ)。同じ添字で引く配列の先頭が 2 MB 境界でそろわないよう、配列の間を 2 KB と 64 byte 空けます。

procon-judge で、作り方と問い合わせの持ち方を書き比べました ($N, Q \le 5 \times 10^5$)。どの問題も木を作るところから測ります。Xeon 6975P-C の x64-gcc の最大は次のとおりです。くわしい記録は algo-notes の notes/tree-queries.md にあります。

| 問題 | この型 | 今の Library |
| --- | --- | --- |
| yosupo-lca (`lca`) | 84.3 ms | HeavyLightDecomposition 184.5 ms |
| yosupo-vertex-add-path-sum (`path` と区間和の木) | 89.8 ms | HLD と BIT 220.5 ms |
| yosupo-vertex-add-subtree-sum (`subtree` と区間和の木) | 31.7 ms | HLD と BIT 80.7 ms |

## 骨格を受ける道具

| 道具 | 何をするか |
| --- | --- |
| [LCA](LCA.md) | lca を $O(1)$ で答える |
| [PathProduct](PathProduct.md) | 1 点の代入と道の積を $O(\log N)$ で答える |
| [TreeDiameter](../../../algo/compute/tree/TreeDiameter.md) | 直径の長さ、両端、道、中心を $O(N)$ で求める |
| [RootedTreeIsomorphism](../../../algo/compute/tree/RootedTreeIsomorphism.md) | 各部分木を同型で分類する |
| [AuxiliaryTree](AuxiliaryTree.md) | 頂点の集合の補助木 (集合と LCA を足した木) を $O(k \log k)$ か $O(k)$ で組む |
| [LongPathDecomposition](LongPathDecomposition.md) | 長さ優先の分解 (高さ、長い子、道の頭、道ごとの DP の区間) を $O(N)$ で出す |
| [LevelAncestor](LevelAncestor.md) | k 番目の祖先を $O(1)$ で答える |
| [CentroidDecomposition3](CentroidDecomposition3.md) | 1/3 重心分解。成分の辺を 2 色に分け、すべてのパスを色の違う組として 1 回ずつ扱う |

[Rerooting](../../engine/tree/Rerooting.md)、[StaticTopTree](../../engine/tree/StaticTopTree.md)、[StaticTopTreeReroot](../../engine/tree/StaticTopTreeReroot.md)、[CentroidDecomposition](CentroidDecomposition.md)、[CentroidDecomposition3](CentroidDecomposition3.md)、[ContourSum](ContourSum.md)、[ContourAdd](ContourAdd.md) は、骨格 Tree を受けるコンストラクタを持ちます。[MoOnTree](../../engine/query/MoOnTree.md) も骨格 Tree を受けるコンストラクタを持ち、今のコンストラクタ (頂点の数と add_edge) も残っています。

旧い名前の `HeavyLightDecomposition` は `Tree` の別名です ([HeavyLightDecomposition](HeavyLightDecomposition.md))。今の提出はそのまま組めます。
