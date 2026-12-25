---
title: 窓の最小と最大 (1 次元と 2 次元)
documentation_of: ../../neo/base/ds/range/sliding_window_extrema.hpp
---

幅 $k$ の窓を 1 つずつずらしたときの、各窓の最小 (比較を渡せば最大など) を、単調な両端キューで $O(n)$ で求めます。高さと幅を決めた 2 次元の窓の版もあります。

```cpp
template <class Sequence, class Compare = std::less<>>
std::vector<std::size_t> sliding_window_argextrema(const Sequence& values, std::size_t k, const Compare& compare = {});  // 各窓で選んだ要素の添字
template <class Sequence, class Compare = std::less<>>
auto sliding_window_extrema(const Sequence& values, std::size_t k, const Compare& compare = {});  // 各窓で選んだ値
template <class T, class Compare = std::less<>>
std::vector<std::vector<T>> sliding_window_extrema_2d(const std::vector<std::vector<T>>& grid, std::size_t kh, std::size_t kw,
                                                      const Compare& compare = {});  // 高さ kh、幅 kw の各窓から選んだ値
```

答えは窓の左端 (2 次元では左上) の昇順に並びます。`compare` は既定の `std::less<>` なら最小、`std::greater<>{}` なら最大を選びます。等しい候補では、添字 (2 次元では行、次に列) の小さいものを選びます。窓が入力より大きいか、窓の幅か高さが 0 なら空を返します。1 次元は $O(n)$ 時間と $O(k)$ の作業領域、2 次元は $O(HW)$ 時間です。`values` は長さを $O(1)$ で取れて添字で引ける列なら何でも受けます。

```cpp
std::vector<int> a = {3, 1, 4, 1, 5, 9, 2};
auto mn = sliding_window_extrema(a, 3);                    // {1, 1, 1, 1, 2}
auto mx = sliding_window_extrema(a, 3, std::greater<>{});  // {4, 4, 5, 9, 9}
```

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Sliding_Window_Extrema.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `sliding_window_extrema_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

AtCoder ABC228 F (2 次元の窓の最大) では、前に 2 次元のセグメント木で書いた NeoLibrary の提出が手元 (M2) で 2256 ms、この関数を使う提出が 37 ms でした。AOJ DSL_3_D では、疎なテーブルで引く提出の 15.3 ms に対して 12.7 ms でした。
