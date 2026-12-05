#pragma once
#include <cassert>
#include <tuple>
#include <utility>
#include "neo/base/core/nt/gcd.hpp"
// 分数計画 (Dinkelbach の方法)。分母が正の実行可能解のうち、比 分子 / 分母 の最大を既約分数で返す。
//   auto [p, q]= dinkelbach(solve);
// solve(num, den) は、比 t = num / den を固定したときの den * 分子 - num * 分母 の最大値と、
// そのときの分子と分母を (値, 分子, 分母) の組で返す。num と den は long long で、den > 0。
// 返ってくる分母も正であること。比の比較は交差積 (128 bit) で行うので、丸めの影響を受けない。
// 比が負でもよく、最初の比は 0 / 1 から始める。
// 反復は、返ってきた比が今の比と同じになったら止まる (そのとき、今の比より大きい比は無い)。
// 高々 max_iterations 回。整数のデータでは数回から十数回で止まる。
template <class Solve> std::pair<long long, long long> dinkelbach(const Solve& solve, int max_iterations= 60) {
 long long num= 0, den= 1;
 for(int it= 0; it < max_iterations; ++it) {
  const auto res= solve(num, den);
  const long long p= (long long)std::get<1>(res), q= (long long)std::get<2>(res);
  assert(0 < q);
  // 返ってきた比が今の比と同じなら、今の比で罰金込みの最大値が 0 なので、そこが最適。
  if((__int128)p * den == (__int128)num * q) {
   const long long g= ::gcd(p, q);
   return std::pair<long long, long long>{p / g, q / g};
  }
  num= p, den= q;
 }
 const long long g= ::gcd(num, den);
 return std::pair<long long, long long>{num / g, den / g};
}
