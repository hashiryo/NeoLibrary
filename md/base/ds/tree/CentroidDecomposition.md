---
title: 重心分解
documentation_of: ../../neo/base/ds/tree/CentroidDecomposition.hpp
---

木 (森でもよい) を重心で切り分ける重心分解です。成分を 1 つ処理するたびに `visit(c, pc)` を呼びます。

成分から重心を取り除くので、頂点は 1 つの子成分にしか現れず、1 点に注目する問い (パスへの作用と点の取得など) に向きます。すべてのパスを色の違う組として 1 回ずつ扱いたいときは [CentroidDecomposition3](CentroidDecomposition3.md) を使います。

```cpp
class CentroidDecomposition;
template <EdgeRange Es> CentroidDecomposition(int n, const Es& es);  // 辺の並びから (森もよい)
explicit CentroidDecomposition(const Tree& t);                      // 骨格 Tree から (森もよい)
CentroidDecomposition(int n, const CSR<int>& adj);                  // 組んである隣接の CSR から
int size() const;
template <class Visit> void run(const Visit& visit);
```

```cpp
CentroidDecomposition cd(n, edges);
cd.run([&](int c, int pc) {
  for (int u : cd.comp2) f(c, u, cd.distc[u]);
});
```

`visit(c, pc)` の `c` は成分の重心、`pc` は `c` の重心木の親 (その成分を切り出したときに取り除いた重心。木の根の成分では -1) です。処理した成分の結果はメンバに残り、次の `visit` まで読めます。

| メンバ | 中身 |
| --- | --- |
| `comp` | 成分の頂点。成分の根 `r` が先頭で、親が子より先に並ぶ |
| `comp2` | `comp` を重心 `c` から近い順に並べたもの |
| `dist` | 添字を頂点にして、`r` からの距離 |
| `distc` | 添字を頂点にして、`c` からの距離 |
| `first` | 添字を頂点にして、`c` からその頂点への道で `c` の次に来る頂点 (`c` 自身は -1) |
| `maxd` | `r` からの最大距離。`maxdc` は `c` からの最大距離 |

`first` は、`c` を取り除いてできる子成分の番号の代わりになります。`dist`、`distc`、`first` は頂点で引く配列なので、成分の外の頂点の値は古いことがあります。成分の頂点 (`comp`、`comp2`) についてだけ読みます。

辺の列は [EdgeRange](../../core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` などです。森でも受けます (辺の数は n - 木の数)。重心分解は木ごとに回ります。木が 1 本なら、頂点 0 の成分を 1 回だけ処理します。骨格 [Tree](Tree.md) を受ける形は、子の列と親を借りるので、隣接を組みません。Tree は `run` の間だけ生きていればよいです。隣接の CSR を受ける形は、隣接を別に持っているときに組み直さずに渡せます。CSR は `run` の間生きている必要があります。

再帰せず、成分の根からの幅優先と、重心からの幅優先で回します。計算量は $O(N \log N)$、作業領域は $O(N)$ です。重心の深さは $\log_2 N + 1$ 以下です。

## 中身

成分ごとに、根 `r` からの幅優先で成分の頂点を集めて親と `dist` を出し、逆順に部分木の大きさを足して、どの隣を切っても残りが半分以下になる最初の頂点を重心 `c` にします。そのあと `c` からの幅優先で `comp2`、`distc`、`first`、`maxdc` を出し、`visit(c, pc)` を呼んでから `c` を取り除き、`c` の隣の成分を積みます。

近傍の出し方は 2 通りあり、辺の列を受ける形は隣接の CSR を、骨格 Tree を受ける形は `children` と `parent` を読みます。どちらも同じ手順ですが、隣をなめる順が違うので、重心の選び方が変わることがあります (どちらも重心の条件は満たします)。
