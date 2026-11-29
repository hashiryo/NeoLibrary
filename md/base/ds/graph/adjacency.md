---
title: 隣接 (CSR)
documentation_of: ../../neo/base/ds/graph/adjacency.hpp
---

辺の列から、頂点ごとの隣接を数え上げのソートで組みます。向きは組むときに選びます (無向、u から v へ、v から u へ)。重みは CSR に持たせず、辺の番号で引く別の配列にします。

```cpp
enum class Dir { both, forward, backward };  // 無向、u から v へ、v から u へ
template <class T> struct CSR {
  std::vector<int> start;  // n + 1 個。頂点 v の隣接は start[v] 以上 start[v + 1] 未満
  std::vector<T> dat;
  int size() const;                           // 頂点の数
  std::span<const T> operator[](int v) const;  // v の隣接の範囲 (範囲 for で回せる)
  std::span<T> operator[](int v);
};
struct Arc { int to, id; };  // (隣の頂点, 辺の番号)
// 汎用の組み立て。start に n + 1 個、dat に (both なら 2m、ほかは m) 個を書く。
// val(i, from, to) が dat に置く値 (頂点の CSR なら to、辺の番号の CSR なら i)。
template <Dir D, class T, EdgeRange Es, class Val> void build_csr(int n, const Es& es, Val val, int* start, T* dat);
template <Dir D, class T, EdgeRange Es, class Val> CSR<T> build_csr(int n, const Es& es, Val val);
template <EdgeRange Es> CSR<int> adjacency_vertex(int n, const Es& es, Dir d);  // 隣の頂点
template <EdgeRange Es> CSR<int> adjacency_edge(int n, const Es& es, Dir d);    // 辺の番号
template <EdgeRange Es> CSR<Arc> adjacency_arc(int n, const Es& es, Dir d);     // (隣の頂点, 辺の番号)
template <class T> std::vector<T> csr_gather(const CSR<int>& ids, const std::vector<T>& values);
```

`es` は [EdgeList](EdgeList.md) の `EdgeRange` (`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など) です。自己ループと多重辺があってもかまいません。組むのは $O(n + m)$ で、メモリは `both` なら $2m + n + 1$ 語、ほかは $m + n + 1$ 語です。

どの向きでも、辺を後ろから置くので、頂点の隣接は辺の番号の昇順に並びます。`adjacency_edge` の並びも `csr_gather` で写す並びも同じ順です。

```cpp
std::vector<std::array<int, 2>> es = {{0, 1}, {1, 2}, {0, 2}};

auto adj = adjacency_vertex(3, es, Dir::both);  // 無向。両端から 2m 個
for (int to : adj[1]) { /* 1 の隣は 0 と 2 */ }

// 重みつきの有向グラフ。辺 i の重みを、隣接の順に並べ直す
std::vector<long long> w = {5, 6, 7};
auto ids = adjacency_edge(3, es, Dir::forward);
auto cw = csr_gather(ids, w);  // adj[v][k] の重みは cw[ids.start[v] + k]

// (隣の頂点, 辺の番号) を 1 回の読み込みで引く
for (Arc a : adjacency_arc(3, es, Dir::forward)[0]) { /* a.to と a.id */ }
```

`build_csr` は、CSR の形を自分で決めたいとき (値の型が違う、`start` と `dat` を作業領域に置く) に使います。`adjacency_vertex` などは、`Dir` を実行時に受けて、`build_csr` を向きごとに呼び分けます。

## 中身

数え上げのソートです。まず辺の列を 1 回なめて、各頂点に入る辺の数を数えます。`start` の累積和を取ったあと、辺を番号の大きい方から置きます。置くたびに `start[u]` を 1 つ手前に進めるので、どの頂点の隣接も辺の番号の昇順になります。`both` のときは 1 本の辺を両端に置くので、`dat` は $2m$ 語です。

`adj[v]` は `dat` の一部を指す `std::span` を返します。`CSR` は `start` と `dat` の 2 本の `std::vector` を持つだけで、隣接の範囲ごとに別の配列は作りません。
