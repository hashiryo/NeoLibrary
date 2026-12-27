---
title: 星を足したグラフの全域最小カット (星の辺の重みの更新つき)
documentation_of: ../../neo/algo/optimize/cut/DynamicStarMinCut.hpp
---

無向グラフ $G$ に頂点 $n$ を 1 つ足し、各頂点 $v$ と重み $\mathrm{star}_v$ の辺で結んだグラフの全域最小カットを、星の辺の重みを 1 本ずつ変えながら求めます。

```cpp
struct DynamicStarCutEdge { int u, v; std::uint64_t weight; };
DynamicStarMinCut(int n, std::span<const DynamicStarCutEdge> edges, std::span<const std::uint64_t> star = {});
std::uint64_t set_star_weight(int v, std::uint64_t w);  // 辺 (v, n) の重みを w にし、全域最小カットの重みを返す
std::uint64_t minimum_cut() const;                      // 今の全域最小カットの重み
std::uint64_t star_weight(int v) const;                 // 辺 (v, n) の重み
std::size_t size() const;                               // 元の頂点の数 n
```

頂点は 0 から n-1 で、n は 1 以上です。平行辺は重みを足し合わせ、自己辺は無視します。`star` が空なら星の辺はすべて重み 0 から始めます。`star` には `vector<long long>` などの、値が 0 以上の整数の列も渡せます。元の辺と星の辺の重みの合計は `std::uint64_t` に収まる必要があります。n が 1 未満なら `std::length_error`、重みの合計が `std::uint64_t` を超えるなら `std::overflow_error` を投げます。

更新は $O(\log n)$、`minimum_cut`、`star_weight`、`size` は $O(1)$ です。構築は、自己辺と重み 0 を除いて平行辺をまとめた辺の数を $r$、$k = \min(n, 2r)$、$D = \max(2, r/\max(1, k))$ として $O(m + n \log n + k r (1 + \log_D k))$ で、森なら $O(m + n \log n)$ です。

## 方式

元のグラフの極点集合 (extreme set) の木を作り、星の辺の重みの変更を、その木を重い道に分けて平衡化した木の上の集約で捌きます (元のコメントと参考文献による)。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Graph/Dynamic_Star_Min_Cut.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `dynamic_star_min_cut_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

Library Checker の global_minimum_cut_of_dynamic_star_augmented_graph で、元の提出 (425815) はケースの最大 43 ms です。前に procon-judge で NeoLibrary の部品 (static top tree など) を組み合わせて書いた提出は、CI の x64 で 641 ms でした。
