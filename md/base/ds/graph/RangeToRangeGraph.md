---
title: 区間から区間へ辺を張るグラフ
documentation_of: ../../neo/base/ds/graph/RangeToRangeGraph.hpp
---

「区間の各頂点から 1 つの頂点へ」「1 つの頂点から区間の各頂点へ」「区間から区間へ」の辺を、$O(\log n)$ 本の辺で表すグラフを組みます。

```cpp
template <class Cost = int> class RangeToRangeGraph {  // Cost が void なら重みを持たない
 public:
  int n;                               // 作ったグラフの頂点の数
  std::vector<std::array<int, 2>> es;  // 辺の並び (EdgeRange)
  std::vector<Cost> weight;            // 辺の番号で引く重み (weight[i] が es[i] の重み)
  explicit RangeToRangeGraph(int vertex_count);  // 元の頂点 0 から vertex_count - 1
  void add(int s, int t, Cost c = 0);                                    // s → t
  void add_from_range(int s_l, int s_r, int t, Cost c = 0);              // [s_l, s_r) の各頂点 → t
  void add_to_range(int s, int t_l, int t_r, Cost c = 0);                // s → [t_l, t_r) の各頂点
  void add_from_range_to_range(int s_l, int s_r, int t_l, int t_r, Cost c = 0);  // [s_l, s_r) → [t_l, t_r)
};
```

区間は半開区間 $l \le x < r$ で、元の頂点の番号で渡します。辺はすべて向きがあります。重みは負でないものを想定しています (Dijkstra や 0-1 BFS で使うため)。`s` と `t` には、元の頂点だけでなく、作ったグラフのどの頂点でも渡せます。

グラフは、元の頂点のほかに区間を表す頂点を持つので、頂点の数は元の頂点の数の 3 倍から始まり、`add_from_range_to_range` を呼ぶたびに 1 つ増えます。作ったグラフは `n`、`es`、`weight` で受けます。`n` は辺を張り終えてから読んでください (張る途中で読むと、`add_from_range_to_range` で増える前の頂点の数になります)。辺の並び `es` は [EdgeRange](../../core/graph/EdgeRange.md) なので、そのまま [隣接](../../core/graph/adjacency.md) の `adjacency_vertex` や `adjacency_arc` に渡せます。重みは辺と組にせず、辺の番号で引く `weight` に持ちます。

強連結成分分解のように重みを使わないときは、`RangeToRangeGraph<void>` にすると `weight` を持たず、記憶と組み立ての時間が減ります。

構築は $O(n)$ で、辺は $4n - 4$ 本です (n は元の頂点の数)。`add_from_range` と `add_to_range` は 1 回 $O(\log n)$ 本、`add_from_range_to_range` は $O(\log n)$ 本の辺を足します。

```cpp
RangeToRangeGraph<long long> g(n);
g.add_from_range(l, r, v, 3);                // [l, r) の各頂点から v へ 3
g.add_to_range(v, l, r, 5);                  // v から [l, r) の各頂点へ 5
g.add_from_range_to_range(l, r, l2, r2, 0);  // [l, r) から [l2, r2) へ。頂点が 1 つ増える

// 辺を張り終えてから g.n と g.es を読む。辺は前に向きなので、forward の隣接を使う
auto adj = adjacency_arc(g.n, g.es, Dir::forward);
std::vector<long long> dist(g.n, INF);
std::priority_queue<std::pair<long long, int>> pq;
dist[0] = 0, pq.emplace(0, 0);
while (!pq.empty()) {
  auto [nd, x] = pq.top();
  pq.pop();
  if (-nd != dist[x]) continue;
  for (Arc a : adj[x]) {
    const long long cost = dist[x] + g.weight[a.id];
    if (dist[a.to] > cost) dist[a.to] = cost, pq.emplace(-cost, a.to);
  }
}
```

## 中身

区間の各頂点への辺は、セグメント木の形をした 2 組の頂点で表します。1 組は親から子へ下る木 (配る木) で、区間を覆う $O(\log n)$ 個の頂点へ 1 本ずつ辺を張れば、その下の葉 (元の頂点) すべてに届きます (`add_to_range`)。もう 1 組は子から親へ上る木 (集める木) で、葉から区間を覆う頂点へ上れば、区間の各頂点から 1 つの頂点へ届きます (`add_from_range`)。どちらの木の辺の重みも 0 です。`add_from_range_to_range` は真ん中に頂点を 1 つ立て、区間からその頂点へ、その頂点から区間へ辺を張ります。

頂点の番号は、今の Library の `RangeToRangeGraph` と同じです。0 以上 n 未満が元の頂点、n 以上 2n 未満が配る木の頂点、2n 以上 3n 未満が集める木の頂点です。
