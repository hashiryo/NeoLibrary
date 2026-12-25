---
title: 各辺を含む 4 閉路の数 (速い版)
documentation_of: ../../neo/algo/count/graph/count_four_cycles.hpp
---

無向グラフの各辺を含む長さ 4 の単純閉路 (C4) の個数を、辺の入力順に返します。[four_cycles](four_cycles.md) と同じものを数えます。

```cpp
std::vector<std::uint64_t> count_four_cycles_per_edge(int n, std::span<const std::pair<int, int>> edges);
```

頂点は 0 から n-1 です。多重辺は別々に数え、自己辺の答えは 0 です。閉路の始点や向きは数え分けません。辺の数 $m$ は 4,000,000 以下で、自己辺と平行辺を除いた辺の数を $d$ として $O(n + m \log m + d \sqrt d)$ です。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Graph/Count_Four_Cycles.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `count_four_cycles_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

procon-judge の CI (run 51742078958) で、同じ中身の写し (Library Checker の counting_c4 の 422037) は、x64 (Xeon Platinum 8573C) の gcc でケースの最大 81.9 ms、[four_cycles](four_cycles.md) を使う提出は 252.5 ms でした。

この型を使う NeoLibrary の提出 (lib-neo-count) は、次の回 (run 51747124932、EPYC 7763) の gcc で 74.5 ms でした。同じ回の four_cycles を使う提出は 211.8 ms で、2.8 倍速くなっています。
