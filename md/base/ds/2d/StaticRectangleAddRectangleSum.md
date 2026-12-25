---
title: 長方形の加算のあとの長方形の和 (オフライン、速い版)
documentation_of: ../../neo/base/ds/2d/StaticRectangleAddRectangleSum.hpp
---

長方形への加算をすべて終えたあとの、長方形の和をまとめて求めます。[RectangleAddRectangleSum](RectangleAddRectangleSum.md) と同じ問題を解きます。

```cpp
struct StaticRectangleAdd { std::int64_t left, bottom, right, top, weight; };
struct StaticRectangleSumQuery { std::int64_t left, bottom, right, top; };
template <std::uint32_t Mod = 998244353>
std::vector<std::uint32_t> static_rectangle_add_rectangle_sum(std::span<const StaticRectangleAdd> additions,
                                                              std::span<const StaticRectangleSumQuery> queries);
```

長方形は、x について $\mathit{left} \le x < \mathit{right}$、y について $\mathit{bottom} \le y < \mathit{top}$ の範囲です。幅か高さが 0 の加算は無視し、幅か高さが 0 の照会は 0 です。`Mod` は正の `std::uint32_t` です。答えは照会の順に、`Mod` (素数でなくてよい) での 0 以上の剰余で返します。加算 $n$ 件、照会 $q$ 件で $O((n + q) \log (n + q))$ です。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Static_Rectangle_Add_Rectangle_Sum.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `static_rectangle_add_rectangle_sum_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

procon-judge の CI (run 51742078958) で、同じ中身の写し (Library Checker の static_rectangle_add_rectangle_sum の 425803) は、x64 (Xeon Platinum 8370C) の gcc でケースの最大 119.3 ms、[RectangleAddRectangleSum](RectangleAddRectangleSum.md) を使う提出は 506.3 ms でした。

この型を使う NeoLibrary の提出 (lib-neo-static) は、次の回 (run 51747124932、EPYC 9V45) の gcc で 75.2 ms でした。同じ回の RectangleAddRectangleSum を使う提出は 369.7 ms で、4.9 倍速くなっています。
