---
title: st 番号付け (順位を返す版)
documentation_of: ../../neo/algo/decide/graph/st_numbering_ranks.hpp
---

無向グラフの st 番号付けを $O(n + m)$ で求めます。各辺を番号の小さい頂点から大きい頂点へ向けると、どの頂点も $s$ から $t$ への道に載る番号付けです。[st_numbering](st_numbering.md) と同じ問題を解きます。

```cpp
std::optional<std::vector<int>> st_numbering_ranks(int n, int s, int t, std::span<const std::pair<int, int>> edges);  // rank[v] が順位
```

`s` の順位は 0、`t` の順位は $n-1$ です。番号付けが無ければ `std::nullopt` を返します。多重辺は受け、自己辺は無視します。`s` と `t` は隣り合っていなくてかまいません。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Graph/ST_Numbering.cpp` (CC0-1.0) の写しです。元の関数名 `st_numbering` が NeoLibrary の [st_numbering](st_numbering.md) と同じなので、名前空間 `sirkit` を `st_numbering_ranks_internal` に改名し、外には `st_numbering_ranks` という名前で出しました。二重読み込みの防ぎのマクロに `NEO_ST_NUMBERING_RANKS_` を付け直し、入力の検査は `NDEBUG` のときに省きます。中のコメントと書式は元のままです。

Library Checker の st_numbering で、手元 (M2) では、この関数を使う提出が 30 ms で写しと同じ、[st_numbering](st_numbering.md) を使う提出が 50 ms でした。答えの順位は `out << *ranks` のように並びのまま書くと速く、要素ごとに区切りの文字列を書くと 10 ms ほど遅くなりました。
