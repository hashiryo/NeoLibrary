---
title: st 順序付け
documentation_of: ../../neo/algo/decide/graph/st_numbering.hpp
---

無向グラフの st 順序付け (st-numbering) を求めます。

```cpp
template <EdgeRange Es>
std::vector<int> st_numbering(int n, const Es& edges, int s, int t);
```

頂点は 0 から n - 1 の番号で、`edges` は無向辺 {a, b} の列です。要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../../base/core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。多重辺はあってもかまいません。自己ループは無いものとします (あっても答えは変わりません)。s と t は異なる頂点で、辺で結ばれている必要はありません。

返す列の v 番目は頂点 v の番号 (0 始まり) です。s が 0、t が n - 1 になり、ほかのどの頂点も、番号の小さい隣と番号の大きい隣を両方持ちます。st 順序が存在しなければ空の列を返します。存在するのは、s と t を結ぶ辺を足したグラフ (既にあれば並行辺を足す) が 2 点連結なときです。s と t がもともと辺で結ばれている入力なら、元のグラフが 2 点連結なときと同じになります。n = 2 で辺が 1 本あるときは、番号付けが s = 0、t = 1 だけなので空にしません。頂点と辺の数の和に比例する時間で求めます。

## 中身

t から DFS をし、s は訪問済みのまま探索しません。s を t の親として木の外に置くので、DFS 木の根は t になります。同じ DFS で、頂点ごとの low (その頂点の部分木から後ろ向きの辺 1 本で届く最小の先頭順) を求めます。親への辺も後ろ向きの辺として数えるので、子 w について low[w] <= 先頭順[par[w]] が常に成り立ち、par[w] が関節点なのは low[w] == 先頭順[par[w]] のときだけになります。

st 順序が無いのは、t から全頂点に届かないとき、par[w] が関節点になるとき、n = 2 で s と t が辺で結ばれていないときの 3 つです。どれでもなければ、s と t を結ぶ辺を足したグラフが 2 点連結なので st 順序があります。

番号は Lempel–Even–Cederbaum の方法で作ります。s と t を結んだ二重連結リストを用意し、先頭順で頂点 w を par[w] の前か後ろに挿していきます。前後は、low[w] の先頭順を持つ頂点の印で選び、挿すたびに par[w] の印を反転させます。最後に s からリストをたどった順が st 順序になります。DFS は再帰を使わず、頂点ごとの反復子と par で回します。

作業領域は u32 の 1 つの領域に取り、2 MB 以上なら Linux では 2 MB 境界の mmap に置いて huge page を頼みます。隣接は辺の列を数え上げのソートで CSR に組みます ([隣接](../../../base/core/graph/adjacency.md) の `build_csr` に u32 の `start` と `adj` を渡します)。procon-judge の yosupo-st-numbering (Library Checker の graph/st_numbering、T ケースで N と M の総和が 2 × 10^5 以下) で書き比べています。写しは Library Checker の C++ 最速の提出 (yosupo_262729、Nachia) で、同じ方法です。

Library Checker の st_numbering には、頂点ごとの反復子を別の列に持たず、作業領域を `std::vector` に取る実装もあります (reinsirk さんの sirkit-cpp-library の `Graph/ST_Numbering.cpp`)。手元 (M2) で計算だけの時間を比べると、頂点と辺が 10 万を超えるグラフではほぼ同じ (0.9〜1.4 倍)、頂点が 5〜10 個のグラフを 2 万個解くと、こちらが 2.4 倍速いです。入出力をそろえた提出の実行時間 (x64-gcc、Xeon 6973P-C) は、ケースの最大が 33 ms と 38 ms でした。
