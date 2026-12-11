---
title: 直並列の最小費用 b-flow
documentation_of: ../../neo/algo/optimize/flow/SeriesParallelMinCostFlow.hpp
---

直並列の網 (木幅 2 以下) の最小費用 b-flow の値を求めます。頂点ごとの収支と、辺ごとの下限、上限、単位費用を受け、収支を満たす流れのうち費用の和が最小のものを探します。

```cpp
template <class T = long long> class SeriesParallelMinCostFlow {
 public:
  struct Edge {
    int from, to;
    T lower, upper, cost;
  };
  SeriesParallelMinCostFlow(int n, std::vector<T> b, std::vector<Edge> edges);
  std::optional<D> solve() const;  // 最小費用。流れが無ければ nullopt
};
```

頂点は 0 から n - 1 の番号で、`b[v]` は頂点 v の収支 (出る量 - 入る量) です。b の和は 0 にしてください。辺は from から to へ、流量が lower 以上 upper 以下で、費用は 1 単位あたり cost です (線形)。`solve()` は、流量が下限と上限の間にあり、どの頂点でも出る量から入る量を引いたものが b に等しい流れのうち、費用の和が最小のものを求めます。`T` は 32 bit か 64 bit の符号付き整数で、値は `T` が 64 bit なら `__int128` で返します。

流れが無いときと、グラフの木幅が 3 以上 (直並列でない) のときは `std::nullopt` を返します。自己ループの辺は収支に効かないので、下限と上限のうち費用が小さいほうの流量での値を足して落とします。流量とポテンシャルは返しません (値だけです)。

## 使い方

```cpp
// 2 頂点を結ぶ 2 本の辺に流量 5 を分け合う。費用の小さい辺から流す。
using Solver = SeriesParallelMinCostFlow<long long>;
std::vector<Solver::Edge> es = {
  {0, 1, 0, 3, 2},
  {0, 1, 0, 10, 5},
};
Solver solver(2, {5, -5}, es);
auto cost = solver.solve();  // 3 * 2 + 2 * 5 = 16
```

## 中身

[直並列の縮約](../../decide/graph/series_parallel.md) の列の順に、辺ごとの費用関数 (流量 x に対する最小費用) を [区分線形な凸関数](../slope/PiecewiseLinearConvex.md) で合成します。縮約の途中の辺は、from へ入る流量 x の関数 F と、内側に消した頂点の b の和 off を持ちます (to から出る流量は x + off)。向きごとに 2 本の関数を持ち、向きをそろえるために作り直しません。

- 次数 1 の頂点: 流れが b_v で決まるので、関数の値を足して頂点を外し、b_v + off を隣の b に移します。
- 直列: 合流する頂点 v について、F(x) = F0(x) + F1(x + off0 + b_v) を和で作ります。逆向きも同様です。
- 並列: 2 本の辺の関数を inf-convolution で畳みます (流量を分け合う)。

和は小さい方を大きい方へ移し、inf-convolution は小さい方の関数の区間をたどるので、辺の数 m に対して O(m log^2 m) の見込みです。流量 x が定義域の外になったとき (上限や下限を守れないとき) は、その場で nullopt を返します。

直列の和と並列の inf-convolution は、どちらも最小費用流の値だけを求めるのに十分です。辺ごとの流量とポテンシャルは、縮約の列を根から逆にたどる次の段で出します。

## 記録

procon-judge の self-flow-mincostflow-chain (鎖、木、環、直線の上の輸送、締切付きの仕事) を、手元の Apple M2 Max でネットワーク単体法 ([最小費用流](MinCostFlow.md) の第 3 引数を true にした版) と比べたところ、値は一致し、iso_chain でおよそ 4 倍、ring でおよそ 14 倍速かったです。buysell は K4 を部分グラフに持ち、deadline も木幅 3 以上なので、どちらも nullopt になります。
