#pragma once
#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフ (頂点 n 個、多重辺も自己ループも可) の各辺を含む C4 (4 辺の閉路) の個数。答えの ans[i] は、4 辺 i, x, y, z が
// C4 に同型な部分グラフを作る x, y, z の非順序組の数。自己ループの答えは 0。4 辺の組合せの数なので答えは long long が要る
// (多重辺が重なると 4.2e14 ほどになる)。
// 頂点を (次数, 番号) の順位に付け替え、同じ両端の辺は重み (本数) にまとめて単純な重みつきグラフにしてから数え、答えを元の辺に
// 配る。数え方は、手間の見積もりの小さいほうを選ぶ。
//   走査: 各 C4 を、4 頂点のうち順位が最大の頂点 v の回で 1 回だけ数える。順位が v より低い頂点だけを通る 2 歩の道 v-w-x を
//   2 回走査し、1 回目で x ごとの道の重みの和 c[x] を作り、2 回目で w を通る分を引いて 2 本の辺に配る。どの x にも道が 1 本しか
//   無い v は、2 回目を省く。隣接の列は順位の低い隣、高い隣の順に置き、高い隣は昇順に並べるので、v より低い隣は列の先頭に
//   固まる。道の数は O(M√M)。
//   表: 全部の頂点の組の共通の隣の数 common を bitset の popcount で作り、辺 (u, v) の答えを、u の隣 x の common[x][v] の和から、
//   x = v の項と、途中で u に戻る道を引いて出す。u の次数が半分を超えるときは、隣でない x の和を全体から引く。重みがすべて 1 で、
//   表が 64 MiB に収まるとき (辺のある頂点が 5792 個以下) だけ使う。
// 全体で O(N + M√M) 時間、O(N + M) の領域 (と、使うときは上の表)。
// 表の方法は、reinsirk の sirkit-cpp-library の Graph/Count_Four_Cycles.cpp (CC0-1.0、
// https://github.com/reinsirk/sirkit-cpp-library) の密なグラフの数え方による。
namespace four_cycles_internal {
using u32= std::uint32_t;
using u64= std::uint64_t;
// 順位に付け替えたグラフ。頂点 v の隣は to[start[v]] から。mid[v] の手前までが順位の低い隣、end[v] の手前までが高い隣 (昇順)。
// eid は元の辺の番号 (同じ両端の辺は代表の番号)、mult はその辺の本数 (simple なら空)。
struct Graph {
 u32 n;
 bool simple= true;
 std::vector<u32> start, mid, end, to, eid, mult;
};
// 辺のある頂点は順位の大きい側の k 個。
inline void count_by_table(const Graph& g, u32 k, long long* ans) {
 constexpr u32 B= 16;
 const u32 off= g.n - k, words= (k + 63) / 64, K= (k + B - 1) / B * B;
 std::vector<u64> adj(std::size_t(k) * words);
 for(u32 v= 0; v < k; ++v)
  for(u32 j= g.start[v + off]; j < g.end[v + off]; ++j) adj[std::size_t(v) * words + (g.to[j] - off) / 64]|= u64(1) << (g.to[j] - off) % 64;
 std::vector<std::uint16_t> common(std::size_t(k) * K);
 std::vector<u32> total(K), sum(K);
 auto deg= [&](u32 v) { return g.end[v + off] - g.start[v + off]; };
 for(u32 u= 0; u < k; ++u) {
  const u64* a= adj.data() + std::size_t(u) * words;
  common[std::size_t(u) * K + u]= deg(u), total[u]+= deg(u);
  for(u32 v= u + 1; v < k; ++v) {
   const u64* b= adj.data() + std::size_t(v) * words;
   u32 c= 0;
   for(u32 w= 0; w < words; ++w) c+= std::popcount(a[w] & b[w]);
   common[std::size_t(u) * K + v]= common[std::size_t(v) * K + u]= c, total[u]+= c, total[v]+= c;
  }
 }
 // u を順位の低い側の端点にする。次数の大きい u ほど、足す列の範囲 (u, k) が短い。
 for(u32 u= 0; u < k; ++u) {
  if(g.mid[u + off] == g.end[u + off]) continue;
  const bool complement= deg(u) > k / 2;
  const u32 b0= u / B * B;
  std::fill(sum.begin() + b0, sum.end(), 0);
  for(u32 x= 0; x < k; ++x)
   if(bool(adj[std::size_t(u) * words + x / 64] >> x % 64 & 1) != complement) {
    const std::uint16_t* row= common.data() + std::size_t(x) * K;
    for(u32 b= b0; b < K; b+= B)
     for(u32 i= 0; i < B; ++i) sum[b + i]+= row[b + i];
   }
  for(u32 j= g.mid[u + off]; j < g.end[u + off]; ++j) {
   const u32 v= g.to[j] - off;
   ans[g.eid[j]]= (complement ? total[v] - sum[v] : sum[v]) - deg(v) - (deg(u) - 1);
  }
 }
}
template <bool Simple> void count_by_walk(const Graph& g, long long* ans) {
 using C= std::conditional_t<Simple, u32, u64>;
 std::vector<u32> cur= g.mid;  // cur[w] の手前までが、いまの v より順位の低い w の隣
 std::vector<C> c(g.n);
 std::vector<u64> acc(g.to.size());  // 隣接の列の位置ごとの答え。最後に辺ごとに足す
 u32 base= 0;                        // Simple のとき、c[x] <= base を 0 本とみなす (c を 0 に戻さずに済ませる)
 for(u32 v= 0; v < g.n; ++v) {
  const u32 vb= g.start[v], ve= g.mid[v];
  if(ve - vb >= 2) {
   if constexpr(Simple) {
    u32 mx= 0;
    for(u32 i= vb; i < ve; ++i)
     for(u32 w= g.to[i], j= g.start[w], je= cur[w]; j < je; ++j) {
      u32& r= c[g.to[j]];
      r= std::max(r, base) + 1, mx= std::max(mx, r);
     }
    if(mx > base + 1)
     for(u32 i= vb; i < ve; ++i) {
      u64 t= 0;
      for(u32 w= g.to[i], j= g.start[w], je= cur[w]; j < je; ++j) {
       const u32 o= c[g.to[j]] - base - 1;
       acc[j]+= o, t+= o;
      }
      acc[i]+= t;
     }
    base= std::max(base, mx);
   } else {
    for(u32 i= vb; i < ve; ++i)
     for(u32 w= g.to[i], j= g.start[w], je= cur[w]; j < je; ++j) c[g.to[j]]+= u64(g.mult[i]) * g.mult[j];
    for(u32 i= vb; i < ve; ++i) {
     u64 t= 0;
     for(u32 w= g.to[i], j= g.start[w], je= cur[w]; j < je; ++j) {
      const u64 o= c[g.to[j]] - u64(g.mult[i]) * g.mult[j];
      acc[j]+= o * g.mult[i], t+= o * g.mult[j];
     }
     acc[i]+= t;
    }
    for(u32 i= vb; i < ve; ++i)
     for(u32 w= g.to[i], j= g.start[w], je= cur[w]; j < je; ++j) c[g.to[j]]= 0;
   }
  }
  for(u32 i= vb; i < ve; ++i) ++cur[g.to[i]];
 }
 for(u32 v= 0; v < g.n; ++v)
  for(u32 j= g.start[v]; j < g.end[v]; ++j) ans[g.eid[j]]+= acc[j];
}
}  // namespace four_cycles_internal
template <EdgeRange Es> std::vector<long long> four_cycles_per_edge(int n, const Es& es) {
 using namespace four_cycles_internal;
 using four_cycles_internal::u32, four_cycles_internal::Graph;  // 利用者が先に書いた同じ名前の別名や型と、あいまいにしない
 const u32 N= n, m= u32(es.size());
 std::vector<long long> ans(m);
 // (次数, 番号) の順位。次数は多重辺も数える。
 std::vector<u32> deg(N), rank(N);
 u32 mx= 0;
 for(const auto& [u, v]: es)
  if(u != v) mx= std::max({mx, ++deg[u], ++deg[v]});
 Graph g;
 g.n= N, g.start.assign(N + 1, 0);
 {
  std::vector<u32> p(mx + 2);
  for(u32 v= 0; v < N; ++v) ++p[deg[v] + 1];
  for(u32 d= 0; d <= mx; ++d) p[d + 1]+= p[d];
  for(u32 v= 0; v < N; ++v) g.start[(rank[v]= p[deg[v]]++) + 1]= deg[v];
 }
 for(u32 v= 0; v < N; ++v) g.start[v + 1]+= g.start[v];
 const u32 k= u32(std::upper_bound(g.start.begin(), g.start.end(), 0u) - g.start.begin()), active= N + 1 - k;
 // 順位の低い隣。同じ隣が 2 回目に出たら、1 回目の辺を代表にしてまとめる。
 g.to.resize(g.start[N]), g.eid.resize(g.start[N]), g.mid.assign(g.start.begin(), g.start.end() - 1);
 for(u32 i= 0; i < m; ++i) {
  const auto& [u, v]= es[i];
  if(u == v) continue;
  const u32 a= rank[u], b= rank[v], j= g.mid[std::max(a, b)]++;
  g.to[j]= std::min(a, b), g.eid[j]= i;
 }
 std::vector<std::pair<u32, u32>> same;  // (まとめた辺, 代表)
 std::vector<u32> &pos= deg, out(N);     // pos[w]: いまの列で隣 w を置いた位置
 std::fill(pos.begin(), pos.end(), ~u32(0));
 for(u32 v= 0; v < N; ++v) {
  const u32 b= g.start[v];
  u32 e= b;
  for(u32 j= b; j < g.mid[v]; ++j) {
   const u32 w= g.to[j], p= pos[w];
   if(p >= b && p < e) {
    if(g.simple) g.simple= false, g.mult.assign(g.to.size(), 1);
    ++g.mult[p], same.emplace_back(g.eid[j], g.eid[p]);
   } else pos[w]= e, g.to[e]= w, g.eid[e]= g.eid[j], ++e, ++out[w];
  }
  g.mid[v]= e;
 }
 // 順位の高い隣。順位の昇順に回るので、昇順に並ぶ。
 g.end= g.mid;
 for(u32 v= 0; v < N; ++v)
  for(u32 j= g.start[v]; j < g.mid[v]; ++j) {
   const u32 w= g.to[j], p= g.end[w]++;
   g.to[p]= v, g.eid[p]= g.eid[j];
   if(!g.simple) g.mult[p]= g.mult[j];
  }
 // 手間の見積もり。走査は 2 歩の道の数の 2 倍、表は popcount の語の数と、足す表の要素の数。
 double walk= 0, table= double(active) * active * active / 128;
 for(u32 v= 0; v < N; ++v) {
  const double o= out[v], d= g.end[v] - g.start[v];
  walk+= o * (d - o) + o * (o - 1) / 2;
  if(o) table+= std::min(d, active - d) * (N - v) / 8;
 }
 if(g.simple && active <= 5792 && table < walk * 2.5) count_by_table(g, active, ans.data());
 else if(g.simple) count_by_walk<true>(g, ans.data());
 else count_by_walk<false>(g, ans.data());
 for(auto [i, j]: same) ans[i]= ans[j];
 return ans;
}
