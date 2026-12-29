#pragma once
#include <cstddef>
#include <cstring>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/util/mmap_alloc.hpp"
// 有向グラフの上の 2 人のゲーム (手番は交互で、動けない手番が負け) を、終局から逆にたどって解く後退解析。
// 局面は 0 から n - 1 の番号で、辺 u -> v は u の手番が v へ進めることを表す。手番の人は、自分が負けないことを
// 最優先し、次に相手を負かすことを選ぶ。
//   RetrogradeResult:
//     result ... +1: 手番の勝ち、-1: 手番の負け、0: 引き分け。
//     length ... 勝つ側は最短、負ける側は最長に指したときの、終局までの手数。動けない局面は 0、引き分けは -1。
//     move   ... 最善の次の局面。手が無い局面は -1。引き分けの局面では、引き分けを保つ次の局面。
//   retrograde_analysis(n, es):
//     es は辺 (u, v) の列 (EdgeRange)。逆向きの辺を CSR に組んでから解く。
//   retrograde_analysis(out_degree, for_each_pred):
//     辺を並べずに解く。out_degree[u] は u から出る辺の本数 (重複も数える)。for_each_pred(v, f) は、
//     辺 u -> v の u ごとに f(u) を呼ぶ。out_degree は値で受け取り、そのまま作業用に使う。
// 終局 (辺が 0 本の局面) をすべて負けとして、幅優先でキューに入れる。キューから取り出す局面の手数は短い順に
// 並ぶので、勝ちの局面は最初に見つかる負けの子が最短、負けの局面は最後に残った勝ちの子が最長になる。
// 全局面の勝ち負けが決まったら、残りのキューは処理しない。決まらなかった局面は引き分けで、引き分けの局面の
// 逆引きを見て、引き分けの局面に move を付ける。どの局面も逆引きをなめるのは高々 1 回なので、O(N + M)。
// 逆向きの CSR とキューは 1 つの領域に取り、512 KB 以上なら Linux では 2 MB 境界の mmap に置いて
// MADV_HUGEPAGE を頼む。
struct RetrogradeResult {
  std::vector<signed char> result;  // +1: 手番の勝ち、-1: 手番の負け、0: 引き分け
  std::vector<int> length;          // 勝つ側は最短、負ける側は最長に指したときの、終局までの手数。引き分けは -1
  std::vector<int> move;            // 最善の次の局面。手が無い局面は -1。引き分けの局面では、引き分けを保つ次の局面
};
namespace retrograde_analysis_internal {
// out_degree は、未解決の局面では残りの子の数、解決した局面では終局までの手数に変わる。que は n 個の int の領域。
template <class ForEachPred>
RetrogradeResult solve(int n, std::vector<int> out_degree, int* que, const ForEachPred& for_each_pred) {
  RetrogradeResult res;
  res.result.assign(n, 0);
  res.length = std::move(out_degree);
  res.move.resize(n);
  int qt = 0, resolved = 0;
  for (int v = 0; v < n; ++v)
    if (res.length[v] == 0) res.result[v] = -1, res.move[v] = -1, que[qt++] = v, ++resolved;
  for (int qh = 0; qh < qt && resolved < n; ++qh) {
    const int v = que[qh], len1 = res.length[v] + 1;
    if (res.result[v] < 0) {
      for_each_pred(v, [&](int u) {
        if (res.result[u] != 0) return;
        res.result[u] = 1, res.length[u] = len1, res.move[u] = v, que[qt++] = u, ++resolved;
      });
    } else {
      for_each_pred(v, [&](int u) {
        if (res.result[u] != 0) return;
        if (--res.length[u] == 0) res.result[u] = -1, res.length[u] = len1, res.move[u] = v, que[qt++] = u, ++resolved;
      });
    }
  }
  if (resolved < n)
    for (int v = 0; v < n; ++v) {
      if (res.result[v] != 0) continue;
      for_each_pred(v, [&](int u) {
        if (res.result[u] == 0) res.length[u] = -1, res.move[u] = v;
      });
    }
  return res;
}
using region_type = alloc_internal::RawRegion<int, false, false, std::size_t(1) << 19>;
}  // namespace retrograde_analysis_internal
template <EdgeRange Es>
RetrogradeResult retrograde_analysis(int n, const Es& es) {
  using retrograde_analysis_internal::region_type;
  const std::size_t m = es.size();
  auto W = [](std::size_t x) { return (x + 15) & ~std::size_t(15); };
  region_type buf(W(std::size_t(n) + 1) + W(m) + W(n));
  int* cur = buf.get();
  int* start = cur;
  cur += W(std::size_t(n) + 1);
  int* pred = cur;
  cur += W(m);
  int* que = cur;
  std::vector<int> out_degree(n, 0);
  std::memset(start, 0, std::size_t(n + 1) * sizeof(int));
  for (const auto& e : es) {
    const auto& [u, v] = e;
    ++out_degree[u];
    ++start[v];
  }
  for (int x = 0; x < n; ++x) start[x + 1] += start[x];
  for (std::size_t i = m; i--;) {
    const auto& [u, v] = es[i];
    pred[--start[v]] = u;
  }
  return retrograde_analysis_internal::solve(n, std::move(out_degree), que, [&](int v, const auto& f) {
    for (int i = start[v], e = start[v + 1]; i < e; ++i) f(pred[i]);
  });
}
template <class ForEachPred>
RetrogradeResult retrograde_analysis(std::vector<int> out_degree, const ForEachPred& for_each_pred) {
  using retrograde_analysis_internal::region_type;
  // out_degree の size は、移す前に読む (同じ呼び出しの引数に size() と move を並べると、移したあとに読む順がある)。
  const int n = int(out_degree.size());
  auto W = [](std::size_t x) { return (x + 15) & ~std::size_t(15); };
  region_type buf(W(n));
  int* que = buf.get();
  return retrograde_analysis_internal::solve(n, std::move(out_degree), que, for_each_pred);
}
