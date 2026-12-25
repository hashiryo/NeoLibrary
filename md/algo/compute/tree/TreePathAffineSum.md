---
title: 木のパスのアフィン写像の合成和 (点と辺の更新つき)
documentation_of: ../../neo/algo/compute/tree/TreePathAffineSum.hpp
---

頂点に値、辺に両方向のアフィン写像を持つ木で、根 $r$ を決めたときの「全頂点 $v$ の値を、$v$ から $r$ へのパスの辺の写像で順に写して足した和」を、値と写像を変えながら求めます。

```cpp
template <class T> class TreePathAffineSum {
  struct Affine { T mul{1}, add{0}; };                         // x -> mul x + add
  struct Edge { int u, v; Affine toward_u, toward_v; };        // u へ向かうとき、v へ向かうときの写像
  TreePathAffineSum(std::span<const T> values, std::span<const Edge> edges);
  void set_vertex(int v, const T& x);
  void set_edge(int i, const Affine& f);                       // 両方向とも f にする
  void set_edge(int i, const Affine& toward_u, const Affine& toward_v);
  T sum_from(int r) const;                                     // 根 r での和
  T all_prod() const;                                          // 根 0 での和 (空なら 0)
  int size() const;
};
```

`T` は可換環の演算 (`+`、`*`) を持つ型 (`ZMod` など) で、`T{0}` が 0、`T{1}` が 1 です。頂点の数からの変換 (`T(count)`) も要ります。辺の番号は `edges` の順です。構築は $O(n \log n)$、更新と `sum_from` は $O(\log n)$、`all_prod` は $O(1)$ です。

## 方式

静的な top tree の各クラスタに、上端と下端のそれぞれへ写して集めた和と、反対側の端からの写像を持ちます。根 $r$ での和は、$r$ の葉のクラスタから上へたどり、兄弟のクラスタの和を $r$ への写像で写して足します ($O(\log n)$ 個のクラスタを読むだけで、木は変えません)。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Graph/Tree_Path_Affine_Sum.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `tree_path_affine_sum_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

Library Checker の point_set_tree_path_composite_sum で、元の提出 (425805) はケースの最大 214 ms です。前に procon-judge で [StaticTopTreeReroot](../../../base/engine/tree/StaticTopTreeReroot.md) を使って書いた提出は、CI の x64 で 742 ms でした。

この型を使う NeoLibrary の提出は、CI (run 51745017346) の gcc で、point_set_tree_path_composite_sum が 288 ms (EPYC 7763、同じ回の写しは 296 ms)、根を固定した point_set_tree_path_composite_sum_fixed_root が 71.5 ms (EPYC 9V45) でした。根を固定した版の同じ回の、前の NeoLibrary の提出は 122.4 ms です。
