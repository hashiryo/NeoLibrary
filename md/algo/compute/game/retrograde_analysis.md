---
title: 後退解析 (retrograde_analysis)
documentation_of: ../../neo/algo/compute/game/retrograde_analysis.hpp
---

有向グラフの上で 2 人が交互に手を進めるゲームの勝敗を、終局から逆にたどって求める後退解析です。動けない手番が負けで、局面は 0 から n - 1 の頂点、辺 u -> v は u の手番が v へ進めることを表します。手番の人は、自分が負けないことを最優先し、次に相手を負かすことを選びます。

```cpp
struct RetrogradeResult {
  std::vector<signed char> result;  // +1: 手番の勝ち、-1: 手番の負け、0: 引き分け
  std::vector<int> length;          // 勝つ側は最短、負ける側は最長に指したときの、終局までの手数。引き分けは -1
  std::vector<int> move;            // 最善の次の局面。手が無い局面は -1。引き分けの局面では、引き分けを保つ次の局面
};
template <EdgeRange Es>
RetrogradeResult retrograde_analysis(int n, const Es& es);
template <class ForEachPred>
RetrogradeResult retrograde_analysis(std::vector<int> out_degree, const ForEachPred& for_each_pred);
```

`es` は辺 (u, v) の列です。要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../../base/core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。重複する辺と自己ループがあってかまいません。重複する辺は手としては同じ行き先になりますが、辺の本数には重複も数えます。

辺が 0 本の局面は負けです。勝ちの局面では勝つ側が最も短く終わる手を選び、負けの局面では負ける側が最も長く終わる手を選びます。`length` はそのときの終局までの手数で、動けない局面は 0 です。勝ち負けが決まらない局面は引き分けで、`length` は -1、`move` は引き分けを保つ次の局面です。

辺の数が多く、辺を並べる場所を取れないときは 2 つ目の口を使います。`out_degree[u]` は u から出る辺の本数 (重複も数える) で、`for_each_pred(v, f)` は辺 u -> v の u ごとに `f(u)` を呼ぶものです。`out_degree` は値で受け取り、そのまま作業用に使います。`for_each_pred` は局面 v ごとに高々 1 回呼びます。

全体の時間は O(N + M) です。2 つ目の口では M が `for_each_pred` の呼ぶ回数の合計です。領域は O(N + M) です。

## 例

頂点 3 は動けず、1 と 2 は 3 へ、0 は 1 と 2 へ進めるグラフです。

```cpp
std::vector<std::array<int, 2>> es = {{0, 1}, {0, 2}, {1, 3}, {2, 3}};
RetrogradeResult r = retrograde_analysis(4, es);
// r.result == {-1, 1, 1, -1}
// r.length == {2, 1, 1, 0}
// r.move[0] は 1 か 2、r.move[1] == 3、r.move[2] == 3、r.move[3] == -1
```

同じグラフを、逆向きの辺を関数で渡して解きます。

```cpp
std::vector<int> out_degree = {2, 1, 1, 0};
auto for_each_pred = [](int v, const auto& f) {
  if(v == 1 || v == 2) f(0);
  if(v == 3) {
    f(1);
    f(2);
  }
};
RetrogradeResult r = retrograde_analysis(out_degree, for_each_pred);
```

## 中身

終局 (辺が 0 本の局面) をすべて負けとして、キューに積みます。キューは幅優先なので、取り出す局面の手数は短い順に並びます。

キューから取り出した局面 v の逆引きの辺 u -> v を見ます。v が負けなら、まだ決まっていない u は勝ちで、手数は `length[v] + 1`、`move[u] = v` です。最初に見つかる負けの子が最短の手数になります。v が勝ちなら、u の残りの子の数を 1 減らします。0 になったら u は負けで、手数は `length[v] + 1`、`move[u] = v` です。最後に残った勝ちの子が最長の手数になります。

キューが尽きたのに勝ち負けが決まらない局面が引き分けです。引き分けの局面 v の逆引きで、引き分けの u に `move[u] = v` を付けます。全局面が決まった時点で、残りのキューは処理しません。どの局面も逆引きをなめるのは高々 1 回なので、O(N + M) です。

`Es` を受ける口は、辺の並びから逆向きの CSR を組んでから同じ処理をします。2 つ目の口は逆引きを関数で受けるので、辺を並べずに済みます。辺が 2 × 7000 × 7000 本ほどになる問題 (局面は 2 n 個) では 2 つ目の口を使います。

配列は減らしています。`out_degree` の領域 (`out_degree` を受ける口では渡された列をそのまま) を、未解決の局面では残りの子の数に、解決した局面では `length` に使います。逆向きの CSR とキューは 1 つの領域に取り、512 KB 以上なら Linux では 2 MB 境界の mmap に置いて huge page を頼みます。`out_degree` を受ける口では、`out_degree` の長さを移す前に読んでから作業用に回します。

## 測った値

procon-judge の atcoder-abc209-e (N <= 2 × 10^5 の単語、頂点は 3 文字の列) で、3 通りの形を同じ束の x64-gcc (AMD EPYC 9V45) で比べた計算だけの時間です。ケースの最大と合計 (ms) です。

| 形 | 最大 | 合計 |
| --- | ---: | ---: |
| 逆向きの CSR とキューを 1 つの領域に取り、huge page を頼む (このヘッダの形) | 3.4 | 14.2 |
| 逆向きの CSR とキューを `std::vector` に取る形 | 4.2 | 18.7 |
| `adjacency_vertex` で逆向きの CSR を組む基本形 | 4.4 | 20.7 |
