---
title: 1/3 重心分解
documentation_of: ../../neo/base/ds/tree/CentroidDecomposition3.hpp
---

木 (森でもよい) の成分を重心で切り、重心の周りの部分木を 2 色に塗り分ける分解です。色の違う 2 頂点を結ぶパスを各ノードで扱うと、どのパスもちょうど 1 つのノードに現れます。

```cpp
class CentroidDecomposition3;
template <EdgeRange Es> CentroidDecomposition3(int n, const Es& es);  // 辺の並びから (森もよい)
explicit CentroidDecomposition3(const Tree& t);                      // 骨格 Tree から (森もよい)
CentroidDecomposition3(int n, const CSR<int>& adj);                  // 組んである隣接の CSR から
int size() const;         // 頂点の数
int node_count() const;   // 分解のノードの数
int centroid(int x) const;         // ノード x の成分の重心
int parent(int x) const;           // 分解の木の親 (根は -1)
int child(int x, int c) const;     // 色 c (0 が赤、1 が青) の子のノード (無ければ -1)
int node_size(int x) const;        // 成分の頂点の数 (成分の辺の数 + 1)
std::span<const int> vertices(int x) const;  // 成分の頂点の並び (先頭が重心)
int parent_pos(int x, int i) const;  // i 番目の頂点の成分での親の位置 (重心は -1)
int dist(int x, int i) const;        // 重心からの距離
int color(int x, int i) const;       // 0 が赤、1 が青。内部のノードの重心だけ -1
int group_end(int x) const;          // 赤の範囲の終わり
int root_node(int v) const;          // v を含む木の、分解の根のノード
CentroidDecomposition3::PathSplit split(int u, int v) const;  // パス u-v を受け持つノードと位置
```

`split(u, v)` は、パス `u-v` を受け持つノード `x` と、そのノードでの `u`、`v` の位置 `pu`、`pv` を返します (`u != v` を前提にします)。`x` では `u` と `v` の色が違い、パスは `u` から重心へ上る道と、重心から `v` へ下る道に分かれます。重心との距離や、重心からのパスの値の前計算 (`vertices` の並びで親から順に配る) と組み合わせて使います。

```cpp
CentroidDecomposition3 cd(n, edges);
const auto [x, pu, pv] = cd.split(u, v);
// ノード x で、u から重心までの値と、重心から v までの値を合成する
```

## 重心分解との違い

[CentroidDecomposition](CentroidDecomposition.md) は成分から重心を取り除くので、頂点は 1 つの子成分にしか現れません。1/3 重心分解は重心の周りの部分木を 2 つの組に分けて、組ごとに重心を足したものを子にします。重心は両方の子に現れ、頂点も複数の成分に現れます。

| | 重心分解 (1/2) | 1/3 重心分解 |
| --- | --- | --- |
| 辺の分け方 | 重心を取り除いて子成分に分ける | 辺を 2 つの組に分ける (どちらも [1/3, 2/3] の辺) |
| 頂点の現れ方 | 1 つの子成分にだけ現れる | 複数の成分に現れうる (重心はすべての段) |
| パスの現れ方 | 重心を通るパスは「別の子成分の頂点の組」 | 色の違う 2 頂点の組 (各段で引き算が要らない) |
| 深さ | $\log_2 N + 1$ 以下 | $1 + \log_{3/2} N$ 以下 |
| 成分の頂点数の総和 | $O(N \log N)$ | $O(N \log N)$ |
| ノードの数 | $O(N)$ | $O(N)$ |

重心分解でパスをまとめて扱うと、同じ子成分の頂点の組を引き算する必要が出ます。max、代入、数の和をとる以外のまとめ方のように逆元が無いと、この引き算ができません。1/3 重心分解は色の違う組だけを見るので、引き算が要りません。代わりに、1 点を固定すると、その頂点が現れるノードの数は $O(\log N)$ に抑えられません (星の中心など)。点に注目する問い (パスへの作用と点の取得など) は、[CentroidDecomposition](CentroidDecomposition.md) のほうが向きます。

## 中身

成分の頂点の並びは、重心を先頭にして、部分木を赤・青の順に並べた深さ優先の並びです。各部分木は連続した区間になるので、`parent_pos` で親をたどれます。2 色に分けるのは、重心の周りの部分木の大きさ (辺の数) を見て、一番大きい部分木が 1/3 以上ならそれ 1 つを赤にして、そうでなければ 1/3 以上になるまで前から積む貪欲法です。どちらの組も辺の数が [1/3, 2/3] に入ります。頂点が 2 つの成分では、2 頂点が赤と青になり、その 1 本の辺がそのノードの組になります。

赤の子の頂点の集合は親の `[1, group_end)` に重心を足したもの、青の子は `[group_end, node_size)` に重心を足したものになります。子の並びは、その集合を重心から根付けた形に組み直したものなので、親の位置から子の位置への対応は別に持ちます (`split` の中で使います)。

再帰せず、成分ごとに重心からの深さ優先で回します。構築は $O(N \log N)$、作業領域は成分の頂点数の総和 $O(N \log N)$ (頂点あたり 4 つの int) です。骨格 [Tree](Tree.md) を受ける形は、根の成分を集めるときだけ `children` と `parent` を読みます。構築のあとは骨格を参照しないので、一時オブジェクトを渡せます。
