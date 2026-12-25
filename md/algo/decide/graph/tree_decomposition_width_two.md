---
title: 幅 2 以下の木分解 (速い版)
documentation_of: ../../neo/algo/decide/graph/tree_decomposition_width_two.hpp
---

無向グラフの幅 2 以下の木分解を求めます。木幅が 3 以上なら `std::nullopt` を返します。[tree_decomposition_width2](tree_decomposition_width2.md) と同じ問題を解きます。

```cpp
struct WidthTwoBag { std::array<int, 3> vertices; int size; };  // vertices の先頭 size 個 (1〜3 個) が袋の頂点
struct WidthTwoTreeDecomposition {
  std::vector<WidthTwoBag> bags;                  // 袋の列
  std::vector<std::pair<int, int>> tree_edges;    // 袋の番号 (0 始まり) で書いた木の辺
  int width;                                      // 得られた分解の幅
};
std::optional<WidthTwoTreeDecomposition> tree_decomposition_width_two(int n, std::span<const std::pair<int, int>> edges);
```

頂点は 0 から n-1 です。多重辺と自己辺を許し、連結でなくても袋は 1 本の木にまとめます。空のグラフでは袋も木の辺も空で、幅は 0 です。$O(n + m)$ です。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Graph/Tree_Decomposition_Width_Two.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `tree_decomposition_width_two_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。参考文献は元のコメントにあります。

procon-judge の CI (run 51742078958) で、同じ中身の写し (Library Checker の tree_decomposition_width_2 の 425827、入出力も元のまま) は、x64 (Xeon Platinum 8370C) の gcc でケースの最大 96 ms、[tree_decomposition_width2](tree_decomposition_width2.md) を使う提出は 160 ms でした。

この型を使う NeoLibrary の提出 (lib-neo-two) は、次の回 (run 51747124932、Xeon Platinum 8573C) の gcc で 145 ms で、同じ回の写しの 158 ms と並びました (前の tree_decomposition_width2 の提出は、この回では測られていません)。
