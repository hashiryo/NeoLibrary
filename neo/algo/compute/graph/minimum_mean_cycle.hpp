#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <limits>
#include <optional>
#include <ranges>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/nt/gcd.hpp"
// 有向の重みつきグラフの、閉路の平均重み (辺の重みの和 / 辺の数) の最小を Karp の方法で求める。自己ループ (長さ 1) と、
// 同じ 2 頂点を結ぶ平行な辺も閉路とみなす。重みは整数で、歩行の重みの和が符号つき 64 bit に収まること。閉路が無ければ
// std::nullopt を返し、あれば平均を既約分数 (num / den、den > 0) で返す。
//   minimum_mean_cycle(n, es, w)
// es は要素を構造化束縛で 2 つの端点に分けられる並びなら何でもよく (EdgeRange)、w は辺の番号で引く重みの並び。辺 i は
// es[i] の [0] から [1] へ向かう (有向)。頂点は 0 から n - 1 の番号。
// Karp の DP: dp[k][v] を、ちょうど k 本の辺を使い、始点をどこにしてもよい歩行の終点 v での重みの和の最小とする
// (dp[0][v] = 0)。平均の最小は、dp[n][v] が有限の v について max_{0 <= k < n} (dp[n][v] - dp[k][v]) / (n - k) を取り、
// v について最小を取ったものになる (Karp 1978)。時間 O(n * m)、記憶 O(n + m)。比は 128 bit の交差積で比べる。
// 閉路そのものは返さない。値が分かれば、辺の重みを w * den - num に直して Bellman-Ford で負閉路を探せば、
// 平均が最小の閉路を 1 本取り出せる。
struct MeanCycle {
 long long num;  // 平均は num / den
 long long den;  // den > 0 で、gcd(|num|, den) = 1
};
namespace minimum_mean_cycle_internal {
constexpr long long inf= std::numeric_limits<long long>::max() / 4;
template <class Es, class Ws> void check_input(int n, const Es& es, const Ws& w) {
 assert(n >= 0);
 assert((std::size_t)es.size() == std::size_t(std::size(w)));
 const int m= (int)es.size();
 for(int e= 0; e < m; ++e) {
  const auto& [a, b]= es[e];
  assert(0 <= a && a < n && 0 <= b && b < n);
  (void)a, (void)b;
 }
}
}  // namespace minimum_mean_cycle_internal
// 有向グラフの最小平均閉路。O(n * m) 時間、O(n + m) 記憶。
template <EdgeRange Es, class Ws>
std::optional<MeanCycle> minimum_mean_cycle(int n, const Es& es, const Ws& w) {
 using W= std::ranges::range_value_t<Ws>;
 static_assert(std::is_integral_v<W>, "minimum_mean_cycle の重みは整数の型で渡すこと");
 const int m= (int)es.size();
 minimum_mean_cycle_internal::check_input(n, es, w);
 if(n == 0 || m == 0) return std::nullopt;
 const long long inf= minimum_mean_cycle_internal::inf;
 // 辺を配列に写す。DP を n 回くり返すので、端点の分解は 1 回だけにする。
 std::vector<int> us(m), vs(m);
 std::vector<long long> ws(m);
 for(int e= 0; e < m; ++e) {
  const auto& [u, v]= es[e];
  us[e]= u, vs[e]= v, ws[e]= (long long)w[e];
 }
 // prev = dp[k - 1] から、1 本伸ばして dp[k] を作り、prev と入れ替える。
 std::vector<long long> prev(n, 0), cur(n);
 auto step= [&]() {
  std::fill(cur.begin(), cur.end(), inf);
  for(int e= 0; e < m; ++e) {
   const long long d= prev[us[e]];
   if(d == inf) continue;
   const long long cand= d + ws[e];
   if(cand < cur[vs[e]]) cur[vs[e]]= cand;
  }
  prev.swap(cur);
 };
 // 1 回目で dp[n] を作る。
 for(int k= 1; k <= n; ++k) step();
 const std::vector<long long> dpn= prev;
 // 2 回目で dp[k] (0 <= k < n) を作り直しながら、v ごとに比の最大を集める。k = 0 の比は dpn[v] / n。
 std::vector<long long> best_num(n), best_den(n, 0);
 std::fill(prev.begin(), prev.end(), 0);
 auto collect= [&](int k) {
  for(int v= 0; v < n; ++v) {
   if(dpn[v] == inf || prev[v] == inf) continue;
   const long long num= dpn[v] - prev[v], den= n - k;
   if(best_den[v] == 0 || (__int128)num * best_den[v] > (__int128)best_num[v] * den) best_num[v]= num, best_den[v]= den;
  }
 };
 collect(0);
 for(int k= 1; k < n; ++k) step(), collect(k);
 // v について比の最小を取る。
 long long num= 0, den= 0;
 for(int v= 0; v < n; ++v) {
  if(best_den[v] == 0) continue;
  if(den == 0 || (__int128)best_num[v] * den < (__int128)num * best_den[v]) num= best_num[v], den= best_den[v];
 }
 if(den == 0) return std::nullopt;  // dp[n] がどの v でも有限でないので、閉路が無い
 const long long g= ::gcd(num, den);
 return MeanCycle{num / g, den / g};
}
