#pragma once
#include <cassert>
#include <vector>
#include "neo/algo/optimize/clique/clique.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフ (n 頂点、辺の並び es) の、重み付きの最大クリークと最大独立集合を 1 つずつ返す。
// 頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び (EdgeRange)、w は各頂点の重み (0 以上) の並びで、大きさは n。
// 返すのは重みの和が最大のクリーク (独立集合) の頂点の列で、並びは探索で選んだ順 (番号の昇順ではない)。
// 和が最大のものは複数あることがあり、そのうちの 1 つを返す。
// 重みが 0 の頂点は、含んでも和が増えないので探索から除く。そのため重みがすべて 0 のときは空の列を返す。
// 自己ループは無視し、多重辺は 1 本として扱う。端点が 0 <= v < n の外、w の大きさが n でない、負の重みがあるときは assert で止まる。
// 探索は clique.hpp の max_clique と同じもので、色の数の代わりに、色ごとの最大の重みの和を上界にする。計算量は最悪 2^n。
namespace weighted_clique_internal {
struct Weights {
 using S= long long;
 const std::vector<long long>& w;
 [[gnu::always_inline]] S operator[](int v) const { return w[v]; }
};
template <bool COMP, EdgeRange Es> std::vector<int> solve(int n, const Es& es, const std::vector<long long>& w) {
 assert(w.size() == std::size_t(n));
 for(int v= 0; v < n; ++v) assert(w[v] >= 0);
 return clique_internal::solve<COMP>(n, es, Weights{w});
}
}  // namespace weighted_clique_internal
// 重み付きの最大クリークを 1 つ返す。重みは 0 以上で、和が最大のクリークの頂点の列を選んだ順 (昇順でない) に返す。
template <EdgeRange Es> inline std::vector<int> max_weight_clique(int n, const Es& es, const std::vector<long long>& w) { return weighted_clique_internal::solve<false>(n, es, w); }
// 重み付きの最大独立集合を 1 つ返す。補グラフの最大重みクリーク。頂点の並びは選んだ順 (昇順でない)。
template <EdgeRange Es> inline std::vector<int> max_weight_independent_set(int n, const Es& es, const std::vector<long long>& w) { return weighted_clique_internal::solve<true>(n, es, w); }
