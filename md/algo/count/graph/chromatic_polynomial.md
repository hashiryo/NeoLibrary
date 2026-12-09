---
title: 彩色多項式
documentation_of: ../../neo/algo/count/graph/chromatic_polynomial.hpp
---

無向グラフの彩色多項式 P(G, x) の係数を返します。P(G, x) は、グラフを x 色で彩色する方法 (隣り合う 2 頂点が同じ色にならない塗り方) の数を x の多項式とみたものです。

```cpp
template <class K, EdgeRange Es>
std::vector<K> chromatic_polynomial(int n, const Es& es);
```

頂点は 0 から n - 1 の番号で、`es` は無向辺 (u, v) の列です。要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../../base/core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。多重辺はあってもかまいません。自己ループがあるグラフは彩色できないので、零多項式 (すべて 0) を返します。

係数は環 `K` の上で計算します。`K` は `ZMod<998244353>` などの法つきの数で、法が素数でなくてもかまいません。返すのは長さ n + 1 の並びで、i 番目が x^i の係数です。頂点が 0 個のグラフでは 1 を返します。

```cpp
std::vector<std::array<int, 2>> es = {{0, 1}, {1, 2}};
auto poly = chromatic_polynomial<ZMod<998244353>>(3, es);  // {0, 1, -2, 1} (x(x-1)^2)
```

## 中身

彩色多項式を $(x)_j = x(x-1)\cdots(x-j+1)$ 基底で持ちます。$f_j[S]$ を「S を j 個の空でない独立集合に分ける分け方の数」とすると $P(G[S], x) = \sum_j f_j[S] (x)_j$ で、S の 1 頂点 v の色の組 (独立集合) C による場合分けで

$$f_j[S] = \sum_{C \ni v,\ C \subseteq S,\ C\ \text{は独立集合}} f_{j-1}[S \setminus C]$$

になります。S ごとに係数の列を 1 本の領域に積み、次の短縮を先に試します。

- **汎用頂点** (S のほかのすべての頂点と隣り合う頂点) は、独立集合の中で 1 人だけになるので、$f[S]$ は $f[S \setminus v]$ を 1 つずらしたものです。
- **単体的頂点** (隣がクリークな頂点) は、隣に使われていない色だけが使えるので、$P(G[S]) = (x - d) P(G[S \setminus v])$ です。次数 d の頂点で、$f_j[S] = f_{j-1}[S \setminus v] + (j - d) f_j[S \setminus v]$。
- S が連結でなければ、成分ごとの多項式の積にします。

どれも効かなければ、次数が最大の頂点 v の色の組 (v を含む独立集合 C) をすべて試します。最後に $(x)_j$ 基底を $O(n^2)$ でベキ基底に直します。

記憶域は、S ごとに popcount(S) + 1 語で、全部で $2^n + n 2^{n-1}$ 語を上限に取ります (n = 20 で 2^24 語)。手間は最悪で $O(3^n n)$ ですが、上の短縮で実際に降りる状態はずっと少ないです (Library Checker の n &le; 20 の全ケースで数 ms から数十 ms)。
