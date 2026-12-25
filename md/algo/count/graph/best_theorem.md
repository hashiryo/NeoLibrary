---
title: BEST 定理 (有向オイラー閉路の数)
documentation_of: ../../neo/algo/count/graph/best_theorem.hpp
---

有向グラフのオイラー閉路の数を、法 $M$ で返します。オイラー閉路は、辺の番号の列が全辺の順列で、続く 2 本がつながり、最後の辺の終点が最初の辺の始点に戻るものです。巡回シフトで移り合うもの (同じ辺から始まるもの) を同じと数えます。

```cpp
template <class Z, EdgeRange Es> Z best_theorem(int n, const Es& es);
```

頂点は 0 から $n - 1$ の番号で、`es` は有向辺 (u, v) の列です ([EdgeRange](../../../base/core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。辺 (u, v) は u から v へ向かう向きです。自己ループと多重辺があってかまいません。辺が 0 本のときは 1 を返します (空の閉路を 1 つと数えます)。入次数と出次数が等しくない頂点があるときと、辺を持つ頂点が 1 つの成分に繋がっていないときは 0 を返します。

$Z$ は `ZMod` で、法は素数、最大の出次数は法より小さいことが条件です ([Factorial](../../../base/core/nt/factorial.md) を使うため)。$O(n^3 + m)$ の時間がかかります。行列式の部分は $n - 1$ 次の正方行列の det なので、法が奇数の素数なら AVX2 の道を通ります。

## 中身

BEST 定理により、辺を持つ頂点が 1 つの成分に繋がっているオイラー有向グラフでは、オイラー閉路の数は次の積になります。ここで $T$ は根へ向かう全域有向木の数です。

$$T \times \prod_v (\mathrm{outdeg}(v) - 1)!$$

根へ向かう全域有向木の数は、どの根を選んでも同じです。実装では、辺の列の最後の辺の始点を根にし、[matrix_tree_directed_to_root](matrix_tree.md) で木の数を求めます。辺を持たない頂点 (孤立点) は、木の数と掛け算のどちらにも入れません。辺を持つ頂点だけを詰め直すので、孤立点があっても正しく数えられます。積の $(\mathrm{outdeg}(v) - 1)!$ は [Factorial](../../../base/core/nt/factorial.md) で作ります。

procon-judge の yosupo-counting-eulerian-circuits で、この関数を使う提出と、同じ計算を提出の中で書いた lib-neo.cpp を比べています。
