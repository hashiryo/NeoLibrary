---
title: 格子の密な 2 次元セグメント木
documentation_of: ../../neo/base/ds/2d/SegmentTree2D.hpp
---

$H$ 行 $W$ 列の格子の全部のマスに値を置き、1 点の代入と長方形の積を $O(\log H \log W)$ で行う、密な 2 次元セグメント木です。点を先に決めて圧縮する [SegTree2D](SegTree2D.md) とは別の形で、格子のマスが全部埋まっているときに向きます。

```cpp
template <class T, class Op> class SegmentTree2D {
  SegmentTree2D(std::size_t h, std::size_t w, T identity, Op op);                                    // 単位元で埋める
  SegmentTree2D(std::size_t h, std::size_t w, std::span<const T> row_major, T identity, Op op);      // 行を連ねた列から
  void set(std::size_t row, std::size_t col, T value);                                                // O(log H log W)
  T get(std::size_t row, std::size_t col) const;                                                      // O(1)
  T prod(std::size_t top, std::size_t left, std::size_t bottom, std::size_t right) const;             // [top, bottom) × [left, right)
  T all_prod() const;
  std::size_t height() const, width() const;
};
```

`op` は結合的で可換、`identity` はその単位元です。構築は $O(HW)$、領域も $O(HW)$ です。空の長方形の積は `identity` です。`std::vector` から型を推論できます。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Segment_Tree_2D.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `segment_tree_2d_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

AOJ 1068 (格子の長方形の最小) で、手元 (M2) では、[KdTree](../kd/KdTree.md) で引く NeoLibrary の提出が 941 ms、この型を使う提出が 28 ms でした (写しは 32 ms)。
