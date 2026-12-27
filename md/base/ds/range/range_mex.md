---
title: 区間の mex (オフライン)
documentation_of: ../../neo/base/ds/range/range_mex.hpp
---

列の区間の mex (含まれない最小の非負整数) を、区間をまとめて受けて答えます。空でない全区間の mex の度数も求められます。

```cpp
struct RangeMexQuery { std::size_t left, right; };  // 半開区間 [left, right)
template <class Values> std::vector<std::size_t> range_mex(const Values& values, std::span<const RangeMexQuery> queries);  // 照会の順
template <class Values> std::vector<std::uint64_t> subarray_mex_histogram(const Values& values);  // mex が 0, 1, ..., N の区間の数
```

区間の長さの最大を $K$ として $O((N + Q) \log K)$ です。`values` は整数の列で、`vector<int>` でも `vector<long long>` でもよく、負の値も受けます。空の区間の mex は 0 です。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Algorithm/Range_Mex.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `range_mex_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

AtCoder ABC194 E (長さ M の窓の mex の最小) で、手元 (M2) では、前に [RangeSet](../set/RangeSet.md) の mex で書いた NeoLibrary の提出が 354 ms、この関数を使う提出が 180 ms でした (どちらも入出力は Scanner と Printer)。
