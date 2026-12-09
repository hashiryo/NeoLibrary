---
title: 最大クリークと最大独立集合
documentation_of: ../../neo/algo/optimize/clique/clique.hpp
---

無向グラフの最大クリーク、最大独立集合、最小頂点被覆、クリークの列挙をします。頂点は 0 から n - 1 の番号で、辺は 2 つの端点を構造化束縛で取り出せる並び ([EdgeRange](../../../base/core/graph/EdgeRange.md)) で受けます。`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>`、メンバが 2 つの自前の struct の並びが渡せます。

```cpp
template <EdgeRange Es>
std::vector<int> max_clique(int n, const Es& es);
template <EdgeRange Es>
std::vector<int> max_independent_set(int n, const Es& es);
template <EdgeRange Es>
std::vector<int> min_vertex_cover(int n, const Es& es);
template <EdgeRange Es, class F>
void enumerate_cliques(int n, const Es& es, const F& out);
```

- `max_clique` は、大きさが最大のクリークを 1 つ返します。
- `max_independent_set` は、大きさが最大の独立集合を 1 つ返します。補グラフの最大クリークとして求めます。
- `min_vertex_cover` は、大きさが最小の頂点被覆を 1 つ返します。番号の昇順で、大きさは n - (最大独立集合の大きさ) です。返す頂点の補集合が最大独立集合になります。
- `enumerate_cliques` は、空でないクリークを 1 つずつ `out(clique)` に渡します。`clique` は `const std::vector<int>&` で、頂点は端点の並びの順に選んだ順です。空のクリークは渡しません。

`max_clique` と `max_independent_set` が返す頂点の並びは選んだ順で、番号の昇順ではありません (今の Library の `get_max_clique`、`get_max_independent_set` と同じ)。最大クリークや最大独立集合は複数あることがあり、そのうちの 1 つを返します。並びそのものが要るときは、受け取ったあとに `std::sort` してください。

自己ループは無視し、多重辺は 1 本として扱います。端点は 0 以上 n 未満であることを前提にし、外れていれば `assert` で止まります。

## 例

4 頂点の四角形 (0–1–2–3–0) では、次のようになります。

```cpp
std::vector<std::array<int, 2>> es = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};
auto mc = max_clique(4, es);           // {3, 2}  (四角形の 1 辺の 2 頂点)
auto mi = max_independent_set(4, es);  // {3, 1}  (向かい合う 2 頂点)
auto vc = min_vertex_cover(4, es);     // {0, 2}  (昇順)
enumerate_cliques(4, es, [](const std::vector<int>& c) { /* {3}, {3, 0}, {3, 2}, {2}, {2, 1}, {1}, {1, 0}, {0} */ });
```

三角形と孤立した頂点 3 のグラフ (0–1–2–0 の三角形) では、`max_clique(4, es)` は 3 頂点の三角形 `{2, 1, 0}`、`max_independent_set(4, es)` は `{3, 2}` (孤立点と三角形の 1 頂点)、`min_vertex_cover(4, es)` は `{0, 1}` を返します。

## 計算量

最大クリークと最大独立集合は分枝限定で、最悪の計算量は $O(2^n)$ です。枝を切る上界に、候補の頂点を次数の大きい順に貪欲彩色した色の数を使います (Tomita の MCS)。ランダムなグラフでは、n が数百でも速く解けます。

作業領域は隣接の bitset で、頂点ごとに $\lceil n / 128 \rceil$ 語 (1 語 16 byte) を持ちます。$n \lceil n / 128 \rceil \cdot 16$ byte で、n = 300 なら 15 KB、n = 5000 なら 3.2 MB、n = 20000 なら 50 MB です。

疎なグラフの最大独立集合は、補グラフが密になるので重くなります。n = 150、辺の密度 10% で 1 秒ほどかかり、今の Library の版も同じです。密度 40〜60% なら n = 200 でも 50 ミリ秒ほどです。

クリークの列挙は、次数の小さい頂点から順に外していく (縮退の順) 順に、外す頂点を必ず含むクリークだけを深さ優先で作ります。どのクリークも 1 回だけ出るので、出力の個数に比例する時間で終わります。ただし、完全グラフのようにクリークが多いグラフでは、出力そのものが $2^n - 1$ 個になります。

## 今の Library との違い

今の Library の `graph/CliqueProblem.hpp` は、`CliqueProblem` を作って `add_edge` を 1 本ずつ呼び、`get_max_clique` などで答えるクラスです。こちらは n と辺の並びを一度に受ける関数にしました。中身は今の Library の核を写したものです。

- 頂点の番号を `unsigned short` から `int` にしました。今の Library は n と 1 行の語数を `unsigned short` で持つので、n が 65536 以上だと正しく動きません。
- 自己ループを無視します。今の Library の `enumerate_cliques` は、自己ループがあると同じ頂点を 2 回含む「クリーク」を出します。
- 独立集合と頂点被覆は、補グラフを組んでから最大クリークを解く形にしました。今の Library も同じで、返す頂点の並びの順も同じです。
