---
title: 木の直径と中心
documentation_of: ../../neo/algo/compute/tree/TreeDiameter.hpp
---

木 (森は受けない) の直径の長さ、両端、道、中心を求めます。辺の重みは、骨格の決まりに合わせて子の頂点に親への辺の重みを載せた配列で受けます。

```cpp
template <class W = int> struct TreeDiameter;  // length、u、v、path、centers
TreeDiameter<int> tree_diameter(const Tree& t);                                       // 重みなし
template <class W> TreeDiameter<W> tree_diameter(const Tree& t, const std::vector<W>& w);  // 重み付き
template <EdgeRange Es, class W> TreeDiameter<W> tree_diameter(int n, const Es& edges, const std::vector<W>& w);
```

```cpp
Tree t(n, edges);
std::vector<long long> w(n);  // w[v] は親への辺の重み。根の値は使わない
// 辺 (a, b) の重みが c のとき、子の側に載せる
w[t.parent(a) == b ? a : b] = c;
TreeDiameter<long long> d = tree_diameter(t, w);
```

| メンバ | 中身 |
| --- | --- |
| `length` | 直径の長さ (道の上の重みの和) |
| `u`、`v` | 直径の両端。`u` は骨格の根から最も遠い頂点、`v` は `u` から最も遠い頂点 |
| `path` | `u` から `v` への道の頂点の列 (両端を含む) |
| `centers` | 離心数 (ほかの頂点までの距離の最大) が最小の頂点の列 |

同じ距離の頂点が複数あるときは、番号の小さい方を選びます。骨格の組み立て方が同じなら、同じ木からは同じ答えが出ます。

`centers` は離心数が最小の頂点です。木では、任意の頂点 `x` の離心数が `max(du[x], dv[x])` (`du`、`dv` は `u`、`v` からの距離) になるので、`u` と `v` からの 2 回の幅優先で出ます。重みが正なら中心は 1 つか 2 つです。重み 0 の辺があると 3 つ以上になることがあります (重み 0 の道など)。

手順は、根からの距離の走査で `u` を選び、`u` からの幅優先で `v` と道の親を出し、`v` からの幅優先で離心数を出す流れです。再帰しません。重みは 0 以上を前提にします (負だと 2 回の幅優先が最遠の頂点を求めません)。森を受けると `assert` で止まります。

辺の列を受ける形は、中で骨格 [Tree](../../../base/ds/tree/Tree.md) を組んでから同じ関数を呼びます。辺ごとの重みの列 `w` は辺の並びと同じ順で、`w.size()` は辺の数です。子の頂点に載せた重みの形は `w.size() == t.size()` を前提にします。

計算量は $O(N)$ で、作業領域は距離の配列 2 本と、幅優先の列と親の配列です。

procon-judge の yosupo-tree-diameter ($N \le 5 \times 10^5$) に、骨格を組んでこの関数を呼ぶ提出 (`lib-neo-tree.hpp`) を置きました。手元 (Apple M2 Max、3 本を 1 回に測って) の algo の最大と合計 (ms) です。

| 提出 | 最大 | 合計 | メモリ MB |
| --- | ---: | ---: | ---: |
| lib-neo-tree.hpp (この関数) | 23.6 | 135.8 | 51.3 |
| lib-neo.hpp (手書きの 2 回の幅優先) | 34.6 | 188.0 | 34.2 |
| reference.hpp | 45.2 | 254.5 | 36.1 |

手書きの版は構築で隣接の CSR を組み、`run` で 2 回の幅優先をします。この関数は構築で骨格を組み (計測区間の外)、`run` では子の CSR の組み立てと 2 回の幅優先をします。道の復元と中心の計算が加わっても、手書きの版より速くなりました。メモリは、骨格と子の CSR と距離の配列 2 本の分だけ増えます。
