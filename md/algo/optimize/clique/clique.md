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

最大クリークと最大独立集合は分枝限定で、最悪の計算量は $O(2^n)$ です。根で頂点を最小幅 (smallest-last。次数の小さい頂点から順に外していった順の逆) に番号を振り直し、その順に全頂点を 1 回だけ貪欲彩色して色の順に番号を振り直します。以後の探索はこの静的な順で彩色しながら、色の大きい頂点から分枝します (BBMC, San Segundo 2011)。枝を切る上界は、候補の頂点をこの順に貪欲彩色した色の数です。節ごとに候補を並べ替えたり作業用の配列を 0 で埋めたりしないので、1 節の手数は候補の頂点 1 つにつき隣接の語数に比例します。最初の最良は、根で候補との隣接がいちばん多い頂点を足していく貪欲クリークです。ランダムなグラフでは、n が数百でも速く解けます。

作業領域は隣接の bitset で、頂点ごとに $\lceil n / 128 \rceil$ 語 (1 語 16 byte) を持ちます。$n \lceil n / 128 \rceil \cdot 16$ byte で、n = 300 なら 15 KB、n = 5000 なら 3.2 MB、n = 20000 なら 50 MB です。根で番号を振り直す間は、振り直した隣接をもう 1 本持ちます (その間だけ 2 倍)。探索は深さ 1 あたり候補集合の $\lceil n / 128 \rceil$ 語と、色の順の頂点と色クラスの境目の $O(n)$ 個を持ちます。

疎なグラフの最大独立集合は、補グラフが密になるので重くなります。n = 150、辺の密度 10% で 1 秒前後かかります。密度 40〜60% なら n = 200 でも 25 ミリ秒ほどです。

クリークの列挙は、次数の小さい頂点から順に外していく (縮退の順) 順に、外す頂点を必ず含むクリークだけを深さ優先で作ります。どのクリークも 1 回だけ出るので、出力の個数に比例する時間で終わります。ただし、完全グラフのようにクリークが多いグラフでは、出力そのものが $2^n - 1$ 個になります。

## 今の Library との違い

今の Library の `graph/CliqueProblem.hpp` は、`CliqueProblem` を作って `add_edge` を 1 本ずつ呼び、`get_max_clique` などで答えるクラスです。こちらは n と辺の並びを一度に受ける関数にしました。最大クリークの核は、今の Library の MCS 風の分枝限定 (節ごとに候補を次数で並べ替えて貪欲彩色する) を、BBMC (最小幅の順と根の彩色で決めた静的な順を使い、候補と色クラスをビット列で持つ) に書き直したものです。

- 頂点の番号を `unsigned short` から `int` にしました。今の Library は n と 1 行の語数を `unsigned short` で持つので、n が 65536 以上だと正しく動きません。
- 自己ループを無視します。今の Library の `enumerate_cliques` は、自己ループがあると同じ頂点を 2 回含む「クリーク」を出します。
- 独立集合と頂点被覆は、補グラフを組んでから最大クリークを解く形にしました。今の Library も同じです。返す頂点の並びは、どちらも探索で選んだ順です。探索の木が違うので、同じ集合でも順は同じとは限りません。
