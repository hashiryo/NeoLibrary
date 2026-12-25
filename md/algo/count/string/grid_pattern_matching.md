---
title: 格子の中の模様の検索 (2 次元の完全一致)
documentation_of: ../../neo/algo/count/string/grid_pattern_matching.hpp
---

文字の格子 ($H$ 行 $W$ 列) の中で、$R$ 行 $C$ 列の模様とすべての文字が一致する長方形の左上を、行優先の順に全部返します。重なる一致も数えます。

```cpp
auto find_grid_pattern(const Text& text, const Pattern& pattern);  // 答えは {行, 列} の並び (0 始まり)
```

`text` と `pattern` は、各行が `std::string_view` に変換できる並び (`std::vector<std::string>` など) です。高さか幅が 0 なら空を返します。行の長さが不揃いな格子は、検査有効時 (NDEBUG でないとき) に `std::invalid_argument` を投げます。時間は $O(H + R + \sigma (HW + RC) + K)$ で、$\sigma$ は模様に出てくる異なる文字の数、$K$ は一致の数です。追加の領域は $O(RC + W + K)$ です。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `String/Grid_Pattern_Matching.cpp` (CC0-1.0) の写しです。名前空間を外しました (内部は `grid_pattern_matching_internal`)。入力の検査は `NDEBUG` のときに省きます。中のコメントと書式は元のままです。

AOJ ALDS1_14_C で、手元 (M2) では、この関数を使う提出が 53 ms、写しが 52 ms でした。
