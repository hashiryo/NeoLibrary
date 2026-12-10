---
title: 辺を足しながら保つ橋と二辺連結成分
documentation_of: ../../neo/base/ds/graph/IncrementalBridgeConnectivity.hpp
---

辺を 1 本ずつ足しながら、橋と二辺連結成分を保ちます。

```cpp
class IncrementalBridgeConnectivity {
 public:
  explicit IncrementalBridgeConnectivity(int n);  // 頂点 0 から n - 1 で、辺は無い
  void add_edge(int u, int v);                    // 辺を 1 本足す (多重辺と自己ループもよい)
  int leader(int v);                              // 二辺連結成分の代表。同じ成分なら同じ値
  int size(int v);                                // 二辺連結成分の頂点数
  bool two_edge_connected(int u, int v);          // 同じ二辺連結成分か
  bool connected(int u, int v);                   // 同じ連結成分か
};
```

`two_edge_connected(u, v)` は、u と v が同じ二辺連結成分か、つまり 2 つの頂点の間のどの 1 本の辺を抜いても連結のままかを返します。`connected` は (橋を抜いてもよいので) もっと弱い、連結成分が同じかです。多重辺と自己ループを渡してもかまいません。

辺を全部足したあとに `leader(v)` でまとめれば、二辺連結成分への縮約が作れます。`add_edge` はならし $O(\log n)$ で、配列は int 4 本 (4n 語) だけです。

```cpp
std::vector<std::array<int, 2>> es = {{0, 1}, {1, 2}, {2, 0}, {2, 3}};

IncrementalBridgeConnectivity ibc(4);
for (auto [u, v] : es) ibc.add_edge(u, v);

for (auto [u, v] : es)
  if (!ibc.two_edge_connected(u, v)) { /* 辺 uv は橋 */ }

// 二辺連結成分への縮約。成分の番号を 0 から振り直す
std::vector<int> id(4, -1);
int k = 0;
for (int v = 0; v < 4; ++v) {
  const int l = ibc.leader(v);
  if (id[l] < 0) id[l] = k++;
  id[v] = id[l];
}
```

## 中身

頂点ごとに、連結成分の union-find (`cp`)、二辺連結成分の union-find (`bp`)、橋の森の親 (`bbf`) を持ちます。辺を足したとき、両端が別の連結成分なら、小さい方の連結成分を大きい方に付け、橋の森は大きい方に付け替えます。両端が同じ連結成分なら、その道が閉路になるので、両端から橋の森を親へ上りながら、z に付けた番号が同じ所 (出会った頂点) までを 1 つの二辺連結成分に縮めます。union-find はどちらも小さい方の根を大きい方に付けるので、縮める手間は合わせて $O(n \log n)$ に収まります。

今の Library の `IncrementalBridgeConnectivity` と同じ実装です。`leader` と `crt` は道を縮めるために再帰しますが、木の高さは小さい方を大きい方に付けることから $O(\log n)$ です。

## どちらを使うか

二辺連結成分の代表と大きさ、二辺連結判定、連結判定だけが要るなら、このヘッダが軽いです。配列は int 4 本で、splay のメモリと定数が乗りません。道の上のブロックの値の集約、道の上の橋の本数、全体の橋の本数が要るなら `IncrementalBridgeBlockTree` を使ってください。`leader`、`two_edge_connected`、`connected` は同じ名前と意味で、ブロックの大きさはこちらの `size(v)` に対して `block_size(v)` です。
