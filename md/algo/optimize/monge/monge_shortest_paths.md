---
title: Monge な DAG の最短路 (O(n)、LARSCH)
documentation_of: ../../neo/algo/optimize/monge/monge_shortest_paths.hpp
---

頂点 $0, \dots, n-1$ で $j < i$ の辺 $j \to i$ を持つ DAG の、頂点 0 からの最短路を、辺の重みが Monge のときに $O(n)$ で求めます。[larsch_dp](larsch_dp.md) と同じ形の DP で、直前の頂点も返します。重みの計算が軽いときは larsch_dp のほうが速いので、こちらは、最短路そのものが要るときか、重みの計算が重いときに使います。

```cpp
template <class T> struct MongeShortestPathResult {
  std::vector<T> distances;     // 頂点 0 からの最短距離
  std::vector<int> predecessors;  // 最短路の直前の頂点 (同じ距離なら最小の直前。始点は -1)
};
template <class Cost, class T = /* cost の戻り値の型 */>
MongeShortestPathResult<T> monge_shortest_paths(int n, Cost cost, T initial = {});  // cost(j, i) は辺 j -> i の重み
```

前提は $\mathrm{cost}(a, c) + \mathrm{cost}(b, d) \le \mathrm{cost}(a, d) + \mathrm{cost}(b, c)$ ($a < b < c < d$) です。`cost(j, i)` は、`j` の距離が確定したあとにだけ呼びます。`i` を呼ぶ順は単調とは限りません。値の型は、足し算と比べ算が正確にできれば何でもよく、Alien DP の (値, 辺の数) の組も渡せます。

選べない辺を一律の大きい値で表すと、前提の不等式が崩れて誤った答えになることがあります。larsch_dp は、短すぎる辺だけなら一律の値でも正しく動きます。辺の長さ $i - j$ に下限 $L$ や上限 $R$ があるときは、足りない長さや超えた長さに比例する値 $B \max(0, L - (i - j))$ と $B \max(0, (i - j) - R)$ を足してください。長さについて凸なので、前提は崩れません。

`cost` と足し算と比べ算が $O(1)$ なら、時間も領域も $O(n)$ です。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Algorithm/Monge_Shortest_Paths.cpp` (CC0-1.0) の写しです。写すときに、名前空間を外し (内部は `monge_shortest_paths_internal`)、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

procon-judge の CI (x64-gcc) で、同じ解き方の提出を [larsch_dp](larsch_dp.md) と比べた値は次のとおりです。ABC355 G は入出力込みの実行時間、ほかは計算だけの時間で、どれもケースの最大です。

| 問題 | 費用の計算 | この関数 | larsch_dp |
| --- | --- | ---: | ---: |
| ABC355 G (Alien DP の内側) | 表を 6 回読む。値は (距離, 個数) の組 | 82 ms | 133 ms |
| yukicoder 703 | 表を 3 回読む | 18.6 ms | 9.1 ms |
| yukicoder 704 | 表を 3 回読む | 18.7 ms | 9.8 ms |
| yukicoder 705 | 表を 3 回読み、3 乗を 2 回 | 15.7 ms | 13.1 ms |
| yukicoder 409 | 表を 1 回読む | 17.2 ms | 13.4 ms |
