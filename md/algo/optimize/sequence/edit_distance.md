---
title: 編集距離 (Levenshtein 距離) と操作列
documentation_of: ../../neo/algo/optimize/sequence/edit_distance.hpp
---

2 つの列の編集距離 (1 文字の挿入、削除、置き換えをそれぞれ 1 回と数えた最小の回数) と、それを実現する編集の操作列を求めます。

```cpp
std::size_t edit_distance(std::string_view a, std::string_view b);                                   // O(nm) 時間、O(min(n, m)) の領域
std::optional<std::size_t> edit_distance_at_most(std::string_view a, std::string_view b, std::size_t k);  // k 以下ならその値
auto edit_alignment(source, target[, equal]);   // 最小の回数と操作の列。std::string_view、std::span、std::vector (span と vector では一致の判定 equal を渡せる)
```

`edit_distance_at_most` は、距離が $k$ を超えるなら `std::nullopt` を返し、帯の中だけを見るので $O(\max(n, m) \cdot \min(2k+1, \min(n, m)+1))$ 時間です。戻り値の型の細部は、ヘッダの冒頭の元のコメントを見てください。`EditAlignment` と `EditAction` は `edit_distance_internal` にあります。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `String/Edit_Distance.cpp` (CC0-1.0) の写しです。同梱の編集操作の復元が別の二重読み込みの防ぎを持つので、名前空間 `sirkit` を `edit_distance_internal` に改名し、外には上の 3 つを `using` で出しました。防ぎのマクロに `NEO_EDIT_DISTANCE_` を付け直しています。入力の検査は `NDEBUG` のときに省きます。中のコメントと書式は元のままです。

AOJ DPL_1_E で、手元 (M2) では、この関数を使う提出が 11 ms、写しが 10 ms でした。
