---
title: 最小共通祖先 (O(1))
documentation_of: ../../neo/base/ds/tree/LCA.hpp
---

木の最小共通祖先を $O(1)$ で答えます。

```cpp
explicit LCA(const Tree& t);
explicit LCA(const std::vector<int>& par);  // 親の列から。根は par[v] < 0
int operator()(int u, int v) const;         // u と v の最小共通祖先。別の木なら -1
```

木は [Tree](Tree.md) か親の列で渡します。森でもかまいません。`Tree` の中身は写すので、作ったあとに捨ててかまいません。親の列がどの $i$ でも `par[i] < i` のときは、重軽分解を作らずに行きがけ順を配るので、`Tree` を作ってから渡すより速くなります。そうでない親の列は、中で `Tree` を作ります。作るのは $O(N \log N)$ です。

## 中身

すべての根の親になる仮の頂点 −1 を足して 1 つの木とみなし、行きがけ順の位置 0 に置きます。位置 i の頂点の親の位置を $A_i$ に並べ、[RangeMin](../range/RangeMin.md) を載せます。u と v の位置を $x < y$ とすると、$A_{x+1}, \ldots, A_y$ の最小の位置の頂点が最小共通祖先です。u が v の祖先なら u の位置が、そうでなければ最小共通祖先から v へ向かう子の親として、最小共通祖先の位置が範囲に現れます。範囲の頂点はどれも最小共通祖先の真の子孫なので、親の位置がそれより前に行くことはありません。別の木の 2 頂点では、範囲に y の木の根が入って最小が 0 になるので、木の番号を持たなくても −1 を返せます。表は $N = 5 \times 10^5$ で 10 MB ほどです。

Tree の `lca` は鎖を上がるので $O(\log N)$ です。procon-judge の yosupo-lca ($N, Q \le 5 \times 10^5$、木を作るところから測る) で、LCA と HLD の `lca` を比べました。Xeon 6975P-C の x64-gcc で、二分木の形のケースは 26.3 ms と 83.0 ms です (今の Library の HeavyLightDecomposition は 178.3 ms)。一直線の木のケースは 20.9 ms と 14.1 ms で、HLD の方が速くなります。記録は algo-notes の notes/rmq.md と notes/tree-queries.md にあります。
