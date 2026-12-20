#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/util/splitmix64.hpp"
// 無向グラフ (n 頂点、辺の並び es) に頂点がちょうど k 個の単純道 (辺が k - 1 本) があるか探し、あれば頂点の列を道の順で返す。
// 見つからなければ空の列を返す。頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び (EdgeRange)。自己ループは無視し、
// 多重辺は 1 本として扱う。端点が 0 <= v < n の外なら assert で止まる。k <= 0 なら空、k == 1 なら n >= 1 で {0}、
// k > n なら空を返す。返す列に同じ頂点は 2 回出ず、続く 2 頂点の間には辺がある。
// 算法は Alon–Yuster–Zwick のカラーコーディング。頂点を k 色に一様に塗り、色の部分集合 S (2^k 通り) ごとに
// 「色がちょうど S の頂点を 1 つずつ使う道で、v で終わるものがある」頂点 v の集合 dp[S] をビット列で持つ。
// dp[{c}] は色 c の頂点の集合。dp[S] の頂点 u から辺 (u, v) をたどったとき、v の色 c が S に無ければ v を
// dp[S ∪ {c}] に入れる。S を小さい順に見れば S ∪ {c} > S なので、1 度の走査で全体が埋まる。dp[全色] が空でなければ
// dp をたどって道を復元して返す。空なら塗り直す。
// 1 回の塗りで k 頂点の道が色がすべて異なる確率は p = k! / k^k (k = 6 で約 0.0154)。R 回塗って見つからない確率は
// (1 - p)^R 以下なので、これが 1e-6 以下になる最小の R を k ごとに決めておく (k = 6 で R = 889)。乱数は種 seed から
// splitmix64 で作り、同じ入力と種なら答えは毎回同じ。片側誤りで、道があるのに空を返すことがある (確率 1e-6 以下)。
// 道が無いときは必ず空を返す。k == 2 だけは辺があるかを直接見る (確実で速い)。脱乱択 (k-perfect hash family) はしない。
// 前処理として、自己ループと重複を除いて辺を整列し、連結成分の大きさが k 未満の頂点を除く (k 頂点の道はその成分に入らない)。
// 1 回の塗りの時間は O(2^k (n + m)) (dp の語の走査と辺のたどり) で、R 回でその R 倍。作業領域は dp が
// 2^k * ceil(n / 64) 語 (k = 6、n = 10000 で 80 KB)、色の集合が k * ceil(n / 64) 語、隣接の CSR が 2 m + n 語、
// 次数が 2 * ceil(n / 64) より大きい頂点の隣接のビット列が O(m) 語。k の上限は assert で 20 にした
// (2^20 * ceil(n / 64) 語。時間の目安は k <= 8 ほど)。
namespace k_path_internal {
// (1 - k! / k^k)^R <= 1e-6 となる最小の R。添字が k。k = 1 は 1 回で必ず見つかる。k = 2 は使わない。
inline constexpr int rounds_table[21]= {1, 1, 20, 55, 141, 353, 889, 2251, 5742, 14743, 38065, 98742, 257154, 671964, 1760960,
                                        4626319, 12180548, 32131426, 84904553, 224693611, 595445792};
}  // namespace k_path_internal
template <EdgeRange Es>
std::vector<int> k_path(int n, const Es& es, int k, std::uint64_t seed) {
 assert(0 <= n);
 if(k <= 0 || k > n) return {};
 if(k == 1) return {0};
 // 辺を (小さい端点, 大きい端点) の 64 bit の鍵にして集め、自己ループは落とす。端点の範囲はここで確かめる。
 std::vector<std::uint64_t> keys;
 keys.reserve(es.size());
 for(const auto& e: es) {
  const auto& [u0, v0]= e;
  const int u= int(u0), v= int(v0);
  assert(0 <= u && u < n && 0 <= v && v < n);
  if(u == v) continue;
  keys.push_back(u < v ? (std::uint64_t(u) << 32) | std::uint32_t(v) : (std::uint64_t(v) << 32) | std::uint32_t(u));
 }
 if(k == 2) {
  if(keys.empty()) return {};
  return {int(keys[0] >> 32), int(keys[0] & 0xffffffffu)};
 }
 assert(k <= 20);
 if(keys.empty()) return {};
 std::sort(keys.begin(), keys.end());
 keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
 // 隣接を CSR (off, to) に組む。
 std::vector<int> off(n + 1, 0);
 for(const std::uint64_t key: keys) ++off[int(key >> 32) + 1], ++off[int(key & 0xffffffffu) + 1];
 for(int v= 0; v < n; ++v) off[v + 1]+= off[v];
 std::vector<int> to(off[n]);
 {
  std::vector<int> cur(off.begin(), off.begin() + n);
  for(const std::uint64_t key: keys) {
   const int u= int(key >> 32), v= int(key & 0xffffffffu);
   to[cur[u]++]= v, to[cur[v]++]= u;
  }
 }
 // 連結成分に分け、大きさが k 以上の成分の頂点だけを残して番号を振り直す。
 std::vector<int> comp(n, -1), comp_size, stk;
 for(int s= 0; s < n; ++s) {
  if(comp[s] != -1) continue;
  const int cid= int(comp_size.size());
  int sz= 0;
  comp[s]= cid, stk.push_back(s);
  while(!stk.empty()) {
   const int u= stk.back();
   stk.pop_back();
   ++sz;
   for(int e= off[u]; e < off[u + 1]; ++e) {
    const int v= to[e];
    if(comp[v] == -1) comp[v]= cid, stk.push_back(v);
   }
  }
  comp_size.push_back(sz);
 }
 std::vector<int> id(n, -1), rev;
 for(int v= 0; v < n; ++v)
  if(comp_size[comp[v]] >= k) id[v]= int(rev.size()), rev.push_back(v);
 const int N= int(rev.size());
 if(N == 0) return {};
 std::vector<int> off2(N + 1, 0);
 for(int i= 0; i < N; ++i) off2[i + 1]= off2[i] + (off[rev[i] + 1] - off[rev[i]]);
 std::vector<int> to2(off2[N]);
 for(int i= 0; i < N; ++i) {
  int p= off2[i];
  for(int e= off[rev[i]]; e < off[rev[i] + 1]; ++e) to2[p++]= id[to[e]];
 }
 const int full= (1 << k) - 1;
 const int W= (N + 63) >> 6;
 // 次数が 2 W より大きい頂点は、隣接を W 語のビット列でも持ち、色の集合との積で足す。
 std::vector<int> bslot(N, -1);
 int nbig= 0;
 for(int u= 0; u < N; ++u)
  if(off2[u + 1] - off2[u] > 2 * W) bslot[u]= nbig++;
 std::vector<std::uint64_t> big(std::size_t(nbig) * W, 0);
 for(int u= 0; u < N; ++u)
  if(bslot[u] >= 0)
   for(int e= off2[u]; e < off2[u + 1]; ++e) {
    const int v= to2[e];
    big[std::size_t(bslot[u]) * W + (v >> 6)]|= std::uint64_t(1) << (v & 63);
   }
 std::vector<std::uint64_t> dp(std::size_t(1 << k) * W);
 std::vector<std::uint64_t> cls(std::size_t(k) * W);
 std::vector<std::uint64_t> nbr(W);
 std::vector<std::uint32_t> cbit(N);
 splitmix64_internal::SplitMix64 rng(seed);
 for(int round= 0; round < k_path_internal::rounds_table[k]; ++round) {
  std::fill(dp.begin(), dp.end(), std::uint64_t(0));
  std::fill(cls.begin(), cls.end(), std::uint64_t(0));
  for(int v= 0; v < N; ++v) {
   const std::uint64_t r= rng.next();
   const int c= int((static_cast<unsigned __int128>(r) * k) >> 64);
   cbit[v]= std::uint32_t(1) << c;
   cls[std::size_t(c) * W + (v >> 6)]|= std::uint64_t(1) << (v & 63);
  }
  for(int c= 0; c < k; ++c)
   std::copy_n(cls.data() + std::size_t(c) * W, W, dp.data() + std::size_t(std::uint32_t(1) << c) * W);
  std::uint64_t* const base= dp.data();
  std::uint64_t* const nb= nbr.data();
  // dp[S] の頂点 u のうち、次数の大きいものは隣接のビット列と色の集合の積を dp[S ∪ {c}] に足し、
  // 残りは隣の和集合 nbr を作って色 c の頂点だけを dp[S ∪ {c}] に足す。
  for(int S= 1; S < full; ++S) {
   const std::uint64_t* const row= base + std::size_t(S) * W;
   bool any= false, touched= false;
   for(int w= 0; w < W; ++w) {
    std::uint64_t x= row[w];
    if(x) any= true;
    while(x) {
     const int u= (w << 6) + __builtin_ctzll(x);
     x&= x - 1;
     if(bslot[u] >= 0) {
      const std::uint64_t* const brow= big.data() + std::size_t(bslot[u]) * W;
      for(int c= 0; c < k; ++c) {
       if(S >> c & 1) continue;
       std::uint64_t* const dst= base + std::size_t(S | (1 << c)) * W;
       const std::uint64_t* const mask= cls.data() + std::size_t(c) * W;
       for(int i= 0; i < W; ++i) dst[i]|= brow[i] & mask[i];
      }
     } else {
      touched= true;
      for(int e= off2[u]; e < off2[u + 1]; ++e) {
       const int v= to2[e];
       nb[v >> 6]|= std::uint64_t(1) << (v & 63);
      }
     }
    }
   }
   if(!any) continue;
   if(touched) {
    for(int c= 0; c < k; ++c) {
     if(S >> c & 1) continue;
     std::uint64_t* const dst= base + std::size_t(S | (1 << c)) * W;
     const std::uint64_t* const mask= cls.data() + std::size_t(c) * W;
     for(int i= 0; i < W; ++i) dst[i]|= nb[i] & mask[i];
    }
    std::fill(nbr.begin(), nbr.end(), std::uint64_t(0));
   }
  }
  const std::uint64_t* const frow= base + std::size_t(full) * W;
  int last= -1;
  for(int w= 0; w < W && last < 0; ++w)
   if(frow[w]) last= (w << 6) + __builtin_ctzll(frow[w]);
  if(last < 0) continue;
  std::vector<int> path(k);
  int v= last, S= full;
  path[k - 1]= rev[v];
  for(int d= k - 1; d > 0; --d) {
   const int prevS= S ^ int(cbit[v]);
   int u= -1;
   for(int e= off2[v]; e < off2[v + 1] && u < 0; ++e) {
    const int w2= to2[e];
    if((int(cbit[w2]) & prevS) && ((base[std::size_t(prevS) * W + (w2 >> 6)] >> (w2 & 63)) & 1)) u= w2;
   }
   assert(u >= 0);
   path[d - 1]= rev[u];
   v= u, S= prevS;
  }
  return path;
 }
 return {};
}
