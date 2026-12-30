---
title: 点の値の長方形アフィン変換と長方形の和 (kd 木、速い版)
documentation_of: ../../neo/base/ds/kd/PointRectangleAffineKDTree.hpp
---

平面上の点の値に、長方形の中の有効な点ごとのアフィン変換 $w \leftarrow a w + b$ をかけながら、長方形の中の有効な点の和を `Mod` で求めます。点の座標は先に全部登録し、どの点も無効な状態から始めます。[KdTree](KdTree.md) に作用を載せても同じことができます。

```cpp
template <std::uint32_t Mod = 998244353> class PointRectangleAffineKDTree {
  struct Point { std::int64_t x, y; };
  struct Rectangle { std::int64_t left, bottom, right, top; };          // 半開 [left, right) × [bottom, top)
  explicit PointRectangleAffineKDTree(std::span<const Point> points = {});
  void set(int id, std::int64_t value);                                // 点 id を有効にして値を value にする
  void range_affine(Rectangle rect, std::int64_t a, std::int64_t b);   // 長方形の中の有効な点を a w + b に
  std::uint32_t range_sum(Rectangle rect);                             // 長方形の中の有効な点の和
};
```

点の番号は登録の順 (0 始まり) です。`Mod` は正の `std::uint32_t` です。同じ座標の点も別々に扱います。あとから有効にした点は、それまでの変換を受け継ぎません。登録できる点の数を $M$ として、`set` は $O(\log M)$、`range_affine` と `range_sum` は $O(\sqrt M)$ です。ほかに `size()`、`active_count()`、`is_active(id)`、`all_sum()` があります。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Point_Rectangle_Affine_KD_Tree.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `point_rectangle_affine_kd_tree_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

procon-judge の CI (run 51742078958) で、同じ中身の写し (Library Checker の dynamic_point_set_rectangle_affine_rectangle_sum の 422756) は、x64 (EPYC 7763) の gcc でケースの最大 640.9 ms、[KdTree](KdTree.md) (当時は KdLazy) を使う提出は 2355.4 ms でした。

この型を使う NeoLibrary の提出 (lib-neo-kdaffine) は、次の回 (run 51747124932、EPYC 7763) の gcc で 644.5 ms でした。同じ回の KdTree (当時は KdLazy) を使う提出は 2326.0 ms で、3.6 倍速くなっています。

8 分の木にまとめた今の [KdTree](KdTree.md) と比べても、run 52638507661 の x64-gcc (EPYC 9V45) で、KdTree の提出は 1419.3 ms、この型の提出は 414.8 ms (3.4 倍) でした。
