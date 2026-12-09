---
title: グラフ的マトロイド
documentation_of: ../../../neo/base/core/matroid/GraphicMatroid.hpp
---

閉路を含まない辺の集合 (森) を独立とするマトロイドです。要素は $n$ 頂点のグラフの辺で、多重辺と自己ループがあってもかまいません。

```cpp
template <EdgeRange Es>
GraphicMatroid(int n, const Es& edges);
```

辺の列は、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。`build` は $O(n + |I|)$、`can_add` と `can_exchange` は $O(1)$、`circuit` は道の長さ $O(|I|)$、`add` と `erase` は歩く頂点数 (下の「付け外し」) です。

## 中身

`build` で森を根付き木にし、深さ、親への辺、オイラー順の入りと出を持ちます。`can_exchange(y, x)` は、y の下側の頂点の部分木に x の両端のちょうど一方が入るかを $O(1)$ で見ます。`circuit(x)` は、x の両端から深いほうを親へたどります。

## 付け外し

`add(x)` と `erase(x)` は、森の辺を 1 本ずつ付け外しして、`can_add`、`can_exchange`、`circuit` をそのまま正しく保ちます (`Updatable`)。成分ごとに、頂点を今の行きがけ順の双方向リストで持っています。

- `add(x)` は、x の両端の成分のうち小さいほうを、x の端点のほうで根に付け替えて、もう一方の端点の最初の子にします。歩くのは小さいほうの成分の頂点だけで、小さいほうを付けるので、付け外しを並べたときの総歩数は $O(n \log n)$ です。
- `erase(x)` は、x の深いほうの端点の部分木を切り離します。歩くのは部分木の頂点だけです。いちばん重い形では $O(n)$ です。
- オイラー順の区間 (`can_exchange` だけが使う) は、`add` のあと古くなるので、次に `can_exchange` を呼んだときに、並びと深さから全部振り直します ($O(n)$)。`erase` のあとの区間は、成分をまたぐ比較にしか使わないので、古いままでかまいません。

`can_add` は成分の番号を比べるだけなので ($O(1)$)、`add` のあとでも `build` を挟まずに使えます。
