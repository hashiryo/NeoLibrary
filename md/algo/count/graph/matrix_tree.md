---
title: 行列木定理 (全域木の数)
documentation_of: ../../neo/algo/count/graph/matrix_tree.hpp
---

辺の列から、無向グラフの全域木の数と、有向グラフの根つき全域有向木の数を、法 $M$ で求めます。ラプラシアンを作り、1 頂点 (有向は根) の行と列を除いた行列式を [det](../../compute/linalg/det.md) で求めます。

```cpp
template <class Z, EdgeRange Es> Z matrix_tree(int n, const Es& es);
template <class Z, EdgeRange Es> Z matrix_tree_directed_from_root(int n, const Es& es, int root);
template <class Z, EdgeRange Es> Z matrix_tree_directed_to_root(int n, const Es& es, int root);
```

| 関数 | 返すもの | 辺 (u, v) の意味 |
| --- | --- | --- |
| `matrix_tree<Z>(n, es)` | 全域木の数 | u と v を結ぶ (両向きに効く) |
| `matrix_tree_directed_from_root<Z>(n, es, root)` | 根から全ての頂点に到達できる全域有向木の数 | u → v |
| `matrix_tree_directed_to_root<Z>(n, es, root)` | 全ての頂点から根に到達できる全域有向木の数 | u → v |

$Z$ は `ZMod` などの体です。辺の列は [EdgeRange](../../../base/core/graph/EdgeRange.md) なら何でもよく、要素を構造化束縛で 2 つの端点に分けられる並び (`vector<std::pair<int, int>>`、`vector<std::array<int, 2>>`、メンバが 2 つの自前の struct の並びなど) を渡せます。自己ループはどの関数でも数えません。多重辺は本数だけ数えます。頂点が 1 個だけのグラフは、辺が自己ループだけでも 1 です。

$n$ 頂点、$m$ 辺のグラフに $O(n^3 + m)$ の時間がかかります。行列式の部分は $n - 1$ 次の正方行列の det なので、法が奇数の素数なら AVX2 の道を通ります。

## 中身

無向グラフでは、次数を対角に、辺 $(u, v)$ ごとに $(u, v)$ と $(v, u)$ に $-1$ を置いたラプラシアン $L$ を作り、頂点 0 の行と列を除いた行列式を求めます。これはどの頂点を除いても同じ値で、全域木の数に等しくなります (行列木定理)。

有向グラフで根から出る全域有向木 (根から全ての頂点に到達できる木) は、入次数を対角に、辺 $u \to v$ ごとに $(u, v)$ に $-1$ を置いたラプラシアンから、根の行と列を除いた行列式です。根へ入る全域有向木は、全ての辺の向きを逆にして同じことをします。実装では、根のぶんだけ添字を 1 つ手前に詰めて、`n - 1` 次の行列を直接作ります。

辺を読むときに行列へ直接足すので、辺の列を持ち直す以外の作業はありません。`det` は法が合成数でも動くので、法が素数でないときも同じ関数が使えます。

procon-judge の yosupo-counting-spanning-tree-undirected と directed ($N \le 500$、$M \le 5 \times 10^5$) では、この関数を使う提出が、`det` を直接呼ぶ今の提出と同じ速さでした。手元 (Apple M2 Max) で、無向は最大 64 ms (今の提出も 64 ms)、有向は 71 ms (同 73 ms) です。辺の列を先に持つ分だけメモリが増え、8.4 MB (同 4.5 MB) でした。
