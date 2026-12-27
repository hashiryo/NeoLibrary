---
title: 辺の切り貼りと部分木の積 (Euler Tour Tree)
documentation_of: ../../neo/base/ds/tree/EulerTourTree.hpp
---

`EulerTourTree` は、森の辺を切り貼りしながら、連結成分の積と、辺 (v, p) について p を親とした v の部分木の積を答える Euler Tour Tree です。部分木への作用も遅延で当てられます。

値の積に逆元と可換があるとき (和など) は、Link-Cut Tree のほうが 2 倍以上速いので、[SubtreeLinkCutTree](LinkCutTree.md) か、部分木への作用も使うなら [SubtreeAddLinkCutTree](SubtreeAddLinkCutTree.md) を使ってください。こちらは、最小値のように逆元の無いモノイドのときに使います。

```cpp
template <class M> class EulerTourTree {
public:
 explicit EulerTourTree(int n);
template <EdgeRange Es>
 EulerTourTree(int n, const Es& edges, const std::vector<T>& a);  // 辺の列から O(N)
 int size() const;                          // 頂点の数
 bool edge_exists(int u, int v) const;
 T get(int v); void set(int v, T x);
 void link(int u, int v), cut(int u, int v);
 bool connected(int u, int v);
 T prod_tree(int v);                        // v の連結成分の積
 int tree_size(int v);                      // v の連結成分の頂点数
 void apply_tree(int v, const E& e);        // 連結成分への作用
 T prod_subtree(int v, int p);              // p を親とした v の部分木の積
 void apply_subtree(int v, int p, const E& e);
};
```

`M` はモノイド (`using T`、`static T ti()`、`static T op(T, T)`) です。作用は `using E`、`mp(T&, E)` か `mp(T&, E, int)`、`cp(E&, E)` で受けます。`int` は積に入っている頂点の数で、0 のときは値を変えないようにしてください (辺の節は頂点として数えません)。部分木への加算と最小値なら [monoid::AddMin](../../core/algebra/monoid/AddMin.md)、和なら [monoid::AddSum](../../core/algebra/monoid/AddSum.md) を渡せます。

`prod_subtree(v, p)` と `apply_subtree(v, p, e)` は、v と p が辺で結ばれていることを前提にします。p を親とした v の部分木は、p から v へ向かう節の直後から、v から p へ向かう節の直前までの区間です。

辺の列が先に分かっているときは、`EulerTourTree(n, edges, a)` で O(N) に組めます。辺の列は、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。各成分の根から反復 DFS で巡回列を作り、区間の中央を根にした釣り合った木を組みます。

## 使い方

```cpp
EulerTourTree<monoid::AffineSum<ZMod<998244353>>> ett(n);
for (int v = 0; v < n; ++v) ett.set(v, a[v]);
for (auto [u, v] : edges) ett.link(u, v);
...
ett.cut(u, v), ett.link(w, x);
ett.apply_subtree(v, p, {b, c});
auto s = ett.prod_subtree(v, p);
```

辺は (u, v) の値で覚えるので、`cut` は `link` したときと逆順でもかまいません。同じ 2 頂点の辺を何度も切って張り直せます。辺の節は free list で使い回すので、節の数は生きた辺の数で決まります。

`link(u, v)` は u と v が別の連結成分にあるときだけ呼んでください。同じ成分の 2 頂点をつなぐと巡回列が二重になり、以後の積と `cut` が壊れます (assert で確かめています)。辺の列からの構築も森 (閉路の無いグラフ) を前提にします。

## 中身

木を、頂点の節と辺ごとの 2 つの向きの節を並べた巡回列にして、splay 木で持ちます。

- `link(u, v)` は、$u$ の列 $A\ u\ B$ と $v$ の列 $C\ v\ D$ を、$A\ u\ (u \to v)\ v\ D\ C\ (v \to u)\ B$ につなぎます。巡回列なので、根を付け替えなくても、$u$ の直後へ $v$ から始まる列を割り込ませれば足ります。splay は 3 回です。
- `cut(u, v)` は、2 つの向きの節で列を 3 つに切り、外側の 2 つをつなぎます。splay は 3 回です。
- `prod_subtree(v, p)` は、$p \to v$ の節を根に、$v \to p$ の節をそのすぐ下に出します。2 つの節の間が $v$ の側です。$v \to p$ が先に来るときは、巡回列の折り返しで 2 つに分かれます。辺の節は頂点の数 0 として扱うので、区間には $v$ の側の頂点だけが入ります。`apply_subtree` は、同じ所に遅延を置きます。

頂点の数は引き算で戻せるので、回転のときは差で直します。祖父母がある段では、2 段の回転をまとめて行い、途中の形の積を書きません。

どの操作も償却 $O(\log N)$ です。1 回だけを見ると $O(N)$ かかることがあります。

直す前の版は、大きさで釣り合いを取る木でした。手元 (Apple M2 Max、gcc 15) で比べた値です。

- yuki-828 の一番重いケースは、545 ms から 303 ms になりました。直線に近い木ほど差が大きく、道の入力では 0.29 倍です。
- dynamic-tree-subtree-add-subtree-sum の大きい 6 ケースの合計は、4083 ms から 3824 ms になりました。
