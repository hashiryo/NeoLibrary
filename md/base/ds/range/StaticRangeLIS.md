---
title: 区間の最長増加部分列 (速い版)
documentation_of: ../../neo/base/ds/range/StaticRangeLIS.hpp
---

列の区間の最長狭義増加部分列の長さを、前処理のあと 1 つずつ答えます。[RangeLIS](RangeLIS.md) と同じ問いに答えます。

```cpp
class StaticRangeLIS {
  template <class Sequence> explicit StaticRangeLIS(const Sequence& values);  // 整数の列 (負の数、重複も可)
  std::size_t length(std::size_t left, std::size_t right) const;             // values[left, right) の長さ (空なら 0)
};
template <class Sequence>
std::vector<std::size_t> static_range_lis_lengths(const Sequence& values,
                                                  std::span<const std::pair<std::size_t, std::size_t>> ranges);
```

前処理は $O(N \log^2 N)$ 時間と $O(N \log N)$ の領域、`length` は $O(\log N)$ です。`static_range_lis_lengths` は区間をまとめて受け、入力の順に長さを返します。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Algorithm/Static_Range_LIS.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `static_range_lis_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。参考文献は元のコメントにあります。

procon-judge の CI (run 51742078958) で、同じ中身の写し (Library Checker の static_range_lis_query の 424985 の部品を、クエリを 1 つずつ渡すハーネスで `length` を呼ぶ形にしたもの) は、x64 (Xeon Platinum 8370C) の gcc でケースの最大 77.5 ms、[RangeLIS](RangeLIS.md) を使う提出は 208.2 ms でした。

この型を使う NeoLibrary の提出 (lib-neo-static) は、次の回 (run 51747124932、EPYC 9V45) の gcc で 51.6 ms でした。同じ回の RangeLIS を使う提出は 130.1 ms で、2.5 倍速くなっています。
