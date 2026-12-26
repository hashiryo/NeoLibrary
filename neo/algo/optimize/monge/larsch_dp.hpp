#pragma once
#include <vector>
// dp[i] = min_{j < i} (dp[j] + w(i, j)) を、w が Monge (行の最小の列が行について単調) のときに解く。
// dp[0] = T() で、返すのは dp[0..n]。w の評価は O(n log n) 回。T は + と < があればよい ((値, 個数) の組なども)。
// 行の dp を確定させる順を分割統治で決める (simplified LARSCH)。行 m の最良の列は、行 l と行 r の
// 最良の列の間に絞れる。先に m を確定させ、[l, m] を解いてから、r を [l+1, m] で引き直し、[m, r] を解く。
// 添字は rows = dp の添字 (0..n)、cols = 直前に選んだ列。w(i, j) は j < i でだけ呼ばれる。
// 短すぎる区間 (i - j < L) には一律の大きい値を返してよい。長すぎる区間は、超えた長さに比例する値を足して表す (一律の値だと誤る)。
// procon-judge の yukicoder 409、703〜705、AOJ 3086、2603 で使う今の Library の
// simplified_larsch_dp.hpp を写したもの。記録は algo-notes の notes/dp-optimization.md にある。
template <class T, class F> std::vector<T> larsch_dp(int n, const F& w) {
 std::vector<T> dp(n + 1, T());
 std::vector<int> best(n + 1);
 // 行 i の候補に、列 a から b を加える (first なら、行 i の初めての候補)。最小の値と列は、書き戻すまで手元の変数に持つ
 // (dp に直接書くと gcc で遅い)。
 auto relax= [&](int i, int a, int b, bool first) {
  int p= first ? a : best[i];
  T v= first ? dp[a] + w(i, a) : dp[i];
  for(int j= a + first; j <= b; ++j)
   if(const T x= dp[j] + w(i, j); x < v) v= x, p= j;
  dp[i]= v, best[i]= p;
 };
 if(n > 0) relax(n, 0, 0, true);  // n == 0 では w(0, 0) を呼ばない (w は j < i でだけ呼ぶ)
 auto rec= [&](auto& rec, int l, int r) -> void {
  if(r - l <= 1) return;
  const int m= (l + r) / 2;
  relax(m, best[l], best[r], true);
  rec(rec, l, m);
  relax(r, l + 1, m, false);
  rec(rec, m, r);
 };
 rec(rec, 0, n);
 return dp;
}
