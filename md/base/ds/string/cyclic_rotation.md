---
title: 巡回シフトの辞書順
documentation_of: ../../neo/base/ds/string/cyclic_rotation.hpp
---

文字列の巡回シフト (回転) を辞書順に並べます。接尾辞配列を同梱しています。

```cpp
std::vector<int> cyclic_rotation_ranks(std::string_view text);                       // 各開始位置の回転の順位
std::vector<int> cyclic_rotation_ranks(std::span<const std::string_view> texts);     // 同じ長さの複数の文字列をまとめて
std::vector<int> cyclic_rotation_order(std::string_view text);                       // 開始位置を回転の辞書順に
std::uint64_t count_cyclic_rotation_pairs(std::string_view first, std::string_view second);  // first の回転 <= second の回転の組の数
```

順位は 0 始まりで、同じ回転は同じ順位になり、欠番はありません。`cyclic_rotation_order` は、同じ順位の開始位置を小さい順に並べます。比較は符号なしのバイトの順です。複数の文字列の順位付けでは、結果の `[i * n + j]` が i 番目の文字列の開始位置 j です。1 つの文字列は $O(n)$、$m$ 個の文字列は $O(mn)$ です。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `String/Cyclic_Rotation_Order.cpp` (CC0-1.0) の写しです。写すときに、名前空間 `sirkit` を `cyclic_rotation_internal` に改名して (同梱の接尾辞配列もこの中) 外には上の 3 つの関数だけを出し、二重読み込みの防ぎのマクロに `NEO_CYCLIC_ROTATION_` を付け直しました。入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

AtCoder ABC272 F で、手元 (M2) では、前に [RollingHash](RollingHash.md) で回転を比べて並べた NeoLibrary の提出が 981 ms、この関数を使う提出が 54 ms でした (どちらも入出力は Scanner と Printer)。
