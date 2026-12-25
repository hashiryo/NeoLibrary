---
title: 置換群 (位数と所属の判定、速い版)
documentation_of: ../../neo/algo/compute/group/PermutationGroup.hpp
---

置換の集合が生成する群について、点を順に止める部分群の列 (固定部分群の鎖) を作り、群の位数と、ある置換が群に入るかを求めます。[permutation_group_order](permutation_group_order.md) と同じく位数を求め、所属の判定もできます。

```cpp
class PermutationGroup {
  using Permutation = std::vector<int>;                                  // p[i] が i の行き先
  PermutationGroup(int n, std::span<const Permutation> generators);
  int degree() const;                                                    // n
  bool contains(std::span<const int> p) const;                           // p が群に入るか。O(n^2)
  std::vector<int> stabilizer_indices() const;                           // i 未満の点を止める置換で i を移せる点の数
  std::uint32_t order_mod(std::uint32_t mod) const;                      // 位数を正の mod で割った余り。O(n)
};
```

構築は、生成元が $G$ 個のとき $O(n^5 + G n^2)$ 時間と $O(n^3)$ の領域です。長さ 0 の置換と、空の生成元の列も受けます。各置換は 0 以上 n 未満の値を重複なく並べた列である必要があります。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Math/Permutation_Group.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `permutation_group_internal`)、入力の検査の多くは `NDEBUG` のときに省きました (次数が負のときは常に `std::invalid_argument` を投げます)。中のコメントと書式は元のままです。参考文献は元のコメントにあります。

procon-judge の CI (run 51745017346、EPYC 7763) で、同じ中身の写し (Library Checker の permutation_group_order の 420512) は gcc でケースの最大 7.24 ms、[permutation_group_order](permutation_group_order.md) を使う提出は 14.42 ms でした。
