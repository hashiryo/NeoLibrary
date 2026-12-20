#pragma once
#include <cassert>
#include <cstdint>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフ (n 頂点、辺の並び es) の最長の単純道の頂点の数を返す。頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び
// (EdgeRange)。自己ループは無視し、多重辺は 1 本として扱う。端点が 0 <= v < n の外なら assert で止まる。
// n = 0 なら 0 を返す。辺が 1 本も無く n >= 1 なら 1 を返す (1 頂点の道)。返すのは頂点の数だけで、道そのものは返さない。
//
// dp[S][v] を「S の頂点をちょうど通って v で終わる道のうちの最長の頂点の数」とする。S の頂点をちょうど通る道の頂点の数は
// |S| に決まるので、dp[S][v] は |S| (v で終わる道がある) か 0 (無い) のどちらかになる。そこで dp[S] を
// 「S をちょうど通って v で終わる道がある v のビット列」1 語で持つ。
// S から v を外した T = S \ {v} について、T をちょうど通って v の隣 u で終わる道があれば、S をちょうど通って v で終わる道がある。
// つまり v は、dp[T] と adj[v] の共通部分が空でないときに dp[S] のビットに入る。S を小さい順に見れば T は先に埋まっている。
// 答えは、dp[S] が 0 でない S の |S| の最大。
// 時間は O(n 2^n) 語の操作 (S ごとに S の頂点を 1 回ずつ見る)。作業領域は 2^n 語 (1 語 4 byte。n = 20 で 4 MB、
// n = 24 で 64 MB)。n の上限は作業領域から assert で 24 にする。目安は n <= 20 ほど。
template <EdgeRange Es>
int longest_path(int n, const Es& es) {
 assert(0 <= n && n <= 24);
 if(n == 0) return 0;
 std::uint32_t adj[24]= {};
 for(const auto& e: es) {
  const auto& [u0, v0]= e;
  const int u= int(u0), v= int(v0);
  assert(0 <= u && u < n && 0 <= v && v < n);
  if(u == v) continue;
  adj[u]|= std::uint32_t(1) << v;
  adj[v]|= std::uint32_t(1) << u;
 }
 const std::uint32_t full= std::uint32_t(1) << n;
 std::vector<std::uint32_t> dp(full, 0);
 std::uint32_t* const d= dp.data();
 int ans= 1;
 for(std::uint32_t S= 1; S < full; ++S) {
  if((S & (S - 1)) == 0) {
   d[S]= S;
   continue;
  }
  std::uint32_t ends= 0;
  for(std::uint32_t t= S; t; t&= t - 1) {
   const int v= __builtin_ctz(t);
   if(d[S ^ (t & -t)] & adj[v]) ends|= t & -t;
  }
  d[S]= ends;
  if(ends) {
   const int pc= __builtin_popcount(S);
   if(pc > ans) ans= pc;
  }
 }
 return ans;
}
