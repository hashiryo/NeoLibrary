---
title: 長方形の和集合の面積
documentation_of: ../../neo/algo/compute/geo/union_of_rectangles_area.hpp
---

軸平行な長方形 `[l, r) × [d, u)` の和集合の面積を返します。

```cpp
template <class K> long long union_of_rectangles_area(const std::vector<std::array<K, 4>>& rects);
```

`rects[i]` は `{l, d, r, u}` で、長方形 `[l, r) × [d, u)` を表します。空の長方形は捨てます。座標は整数の型 `K` で受け、戻り値は `long long` です。計算量は $O(N \log N)$ です。

## 仕組み

$x$ で走査し、$y$ の方向に覆われていない長さを持ちます。$y$ の端点を座標圧縮し、隣り合う端点の間を 1 つの区間として、区間の列の上に 8 分木を作ります。

木の節は、子ごとに次の 2 つを持ちます。

- `cover`：その子を丸ごと覆う長方形の枚数
- `gap`：その枚数を見ないときに、子の中で覆われていない長さ

`cover` が 0 の子の `gap` の和が、節の中で覆われていない長さになります。長方形の出入りでは、葉の段から上へ、範囲の端の子だけを数え直し、変わった分を親に渡します。1 つの節の 8 個の子は 64 byte に収まり、AVX2 で同時に更新します。

AVX2 の命令を使うので、判定サイトで有効になっていなければ `#pragma GCC target` で有効にしてください ([simd](../../../base/core/util/simd.md))。

端点と、長方形の始まりと終わりは、[radix_sort](../../../base/core/util/radix_sort.md) で並べます。幅と高さが $2^{32}$ 未満なら、32 bit で計算します。

手元 (M2、SIMDe) で、50 万枚の長方形に 95〜132 ms かかります (2026-12-23)。前は、2 分木と `std::sort` と二分探索で 446〜558 ms でした。

procon-judge の yosupo-area-of-union-of-rectangles の `lib-neo` で測っています。
