---
title: k 番目までの s-t 歩行 (Eppstein)
documentation_of: ../../neo/algo/compute/graph/k_shortest_walk.hpp
---

s から t への短いほうから k 本の歩行 (同じ頂点と辺を何度通ってもよい) の長さを、短い順に返します。

```cpp
template <EdgeRange Es, class Ws>
std::vector<std::ranges::range_value_t<Ws>> k_shortest_walks(int n, int s, int t, int k, const Es& es, const Ws& w);
```

頂点 n 個の有向グラフを、辺の並び `es` と、辺の番号で引く重みの並び `w` で渡します (`w[i]` が辺 i の重み、辺 i は `es[i]` の `[0]` から `[1]` への有向辺)。`es` の要素は構造化束縛で 2 つの端点に分けられる型なら何でもかまいません ([EdgeRange](../../../base/core/graph/EdgeRange.md))。重みは 0 以上で、返す長さが `w` の要素の型に収まる必要があります。多重辺と自己ループがあってよいです。長さが同じ歩行は、通る辺の列が違えば別の歩行として数えます。

返すのは、短い順に `k` 本までの長さです。歩行が `k` 本に足りなければ、あるだけ返します。歩行が 1 本も無ければ空を返します。s = t のときは、長さ 0 の歩行 (何も通らない) を 1 本目に数えます。

```cpp
std::vector<std::array<int, 2>> es = {{0, 1}, {1, 2}, {2, 1}, {1, 2}};
std::vector<long long> w = {1, 1, 1, 1};
auto len = k_shortest_walks(3, 0, 2, 3, es, w);  // {2, 2, 4}
```

## 中身

Eppstein の方法です。

1. t から逆向きに Dijkstra して、`d[v] = dist(v, t)` を出します。`d[s]` が無限なら歩行はありません。
2. t へ向かう最短路の木を作ります。各頂点 v の木の辺は、`d[v] = 重み + d[行き先]` を満たす、Dijkstra が緩めた辺 1 本です。
3. 木の辺でない辺 e = (u → v) を「横道」と呼び、$\delta(e) = w(e) + d[v] - d[u] \ge 0$ を持たせます。
4. 各頂点 v について、v から t への木の道の上の横道を全部入れた永続のヒープ H(v) を作ります。H(v) = meld(v から出る横道, H(木の子)) を、木の順 (t から外へ) に計算します。
5. 列挙します。最初の答えは `d[s]` です。優先度付きキューに `(d[s] + δ(H(s) の根), 根)` を入れ、取り出した `(cost, h)` を答えに足し、h の左の子・右の子 (同じ位置にある別の横道) と、横道を取ったあとの続きの H(行き先) の根を、δ の差だけ cost を直して入れます。

ヒープは経路複写の永続左ist ヒープです。節を書き換えず、melding のたびに通った節を写すので、同じ節を複数の H(v) から共有できます。手間は $O((n + m) \log n + k \log k)$ です。
