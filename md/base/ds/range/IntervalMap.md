---
title: 同じ値の区間の並びとして持つ列 (区間の代入)
documentation_of: ../../neo/base/ds/range/IntervalMap.hpp
---

長さ $n$ の列を、同じ値が続く区間 (run) の並びとして持ち、区間への値の代入と 1 点の取得をします。いわゆる ODT の形です。

```cpp
template <class T> class IntervalMap {
  struct Run { std::size_t left, right; T value; };        // 半開区間 [left, right) がどれも value
  IntervalMap();                                          // 空の列
  IntervalMap(std::size_t n, const T& value);             // 長さ n の一様な列
  explicit IntervalMap(std::span<const T> values);        // 列から (同じ値の続きをまとめる)
  std::size_t size() const, run_count() const;            // 長さ、区間の数
  const T& get(std::size_t i) const;                      // 位置 i の値
  Run run_at(std::size_t i) const;                        // i を含む区間
  std::vector<Run> runs() const;                          // 全区間を左から
  void assign(std::size_t l, std::size_t r, const T& value);  // [l, r) を value にし、隣の同じ値の区間とまとめる
};
```

区間の数を $r$ として、`get` と `run_at` は $O(\log r)$、`assign` は $O(\log r + \text{消える境界の数})$ です。保持する領域は区間の数に比例します。`T` はコピーでき、`==` で同じ値かを判定します。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Interval_Map.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `interval_map_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

AOJ DSL_2_D (区間の代入と 1 点の取得) では、手元 (M2) で、遅延の [SegmentTree](SegmentTree.md) で書いた提出の 28 ms に対して 34 ms で、速さの得はありませんでした。区間の並びをそのまま扱える (区間の数え上げや走査ができる) 道具として置いています。
