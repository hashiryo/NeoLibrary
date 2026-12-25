---
title: 長方形の加算と点の取得 (オフライン、速い版)
documentation_of: ../../neo/base/ds/2d/rectangle_add_point_get.hpp
---

長方形への加算と点の値の取得を、全部の操作を先に受け取って時刻の順に答えます。[OfflineRectangleAddPointGet](OfflineRectangleAddPointGet.md) と同じ問題を解きます。

```cpp
struct RectangleAdd { std::int64_t left, bottom, right, top, weight; };
struct RectanglePointGet { std::int64_t x, y; };
using RectangleAddPointGetOperation = std::variant<RectangleAdd, RectanglePointGet>;
std::vector<std::int64_t> offline_rectangle_add_point_get(std::span<const RectangleAdd> initial,
                                                          std::span<const RectangleAddPointGetOperation> operations);
```

最初に `initial` の長方形を置き、`operations` を順に行って、取得の答えを取得の順に返します。長方形は半開区間の積 $[\mathit{left}, \mathit{right}) \times [\mathit{bottom}, \mathit{top})$ で、幅か高さが 0 の長方形は無視します。値は $2^{64}$ を法として足し、`std::int64_t` に読み替えて返します。最初の長方形 $n$ 個、操作 $q$ 個で $O((n + q) \log^2 (n + q))$ です。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Offline_Rectangle_Add_Point_Get.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `rectangle_add_point_get_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

procon-judge の CI (run 51742078958) で、同じ中身の写し (Library Checker の rectangle_add_point_get の 425314) は、x64 (EPYC 7763) の gcc でケースの最大 37.8 ms、[OfflineRectangleAddPointGet](OfflineRectangleAddPointGet.md) を使う提出は 140.3 ms でした。

この型を使う NeoLibrary の提出 (lib-neo-ops) は、次の回 (run 51747124932、EPYC 9V45) の gcc で 25.0 ms でした。同じ回の OfflineRectangleAddPointGet を使う提出は 128.4 ms で、5.1 倍速くなっています。
