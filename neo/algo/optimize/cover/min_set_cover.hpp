#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>
// 最小集合被覆 (minimum set cover) を分枝限定で求める。要素は 0 から m - 1 の番号で、sets[i] は集合 i が覆う
// 要素の番号の列 (同じ集合の中に同じ要素は 2 回出ない)。すべての要素を覆う集合の選び方のうち、選ぶ集合の数が
// 最小のものを返す。返す列は集合の番号 (sets の添字) を昇順に並べたもの。覆えない要素があれば std::nullopt。
// m == 0 なら空の列を返す。
// - 還元 (根): 空の集合を外す。ほかの集合に含まれる集合を外す (同じ集合なら番号の小さいほうを残す)。
// - 還元 (各節): 覆われていない要素のうち、残っている集合で覆えるものが 1 つしかない要素があれば、その集合を
//   選ぶ (強制選択)。選んだあとも同じ判定を繰り返す。
// - 分枝: 覆われていない要素のうち、覆える残りの集合がいちばん少ない要素 (MRV) を選び、その要素を覆う集合を
//   利得 (新たに覆う要素の数) の大きい順に試す。j 番目の候補を選ぶ枝では、0 から j - 1 番目の候補をこの枝の
//   下で使えないことにする (同じ選び方を重ねて探さない)。残りの覆いがほかの候補に含まれる候補は試さない。
// - 上界: 最初の上界は、新たに覆う要素がいちばん多い集合を選ぶ貪欲な被覆と、覆える残りの集合が少ない要素を
//   重く見る貪欲な被覆 (重みは残りの候補の数の逆数) の 2 つを作り、少ないほうで作る。探索でより少ない解が
//   見つかるたびに更新する。
// - 下界: 覆われていない要素の数を、残っている集合が覆える要素の数の最大で割って切り上げたものと、互いに
//   同じ残りの集合で覆えない要素を貪欲に詰め込んだ数 (最初に MRV の要素を詰め、続けて残りの要素を添字の
//   小さい順に詰めた数と大きい順に詰めた数の大きいほう)。大きいほうを使い、今までの最良の数とこの下界で
//   枝を切る。
// 要素と集合はビット列で持つ: elem_sets[e] は要素 e を覆う集合のビット列 (集合の数 R のビット)、set_elems[s] は
// 集合 s が覆う要素のビット列 (要素の数 m のビット)。1 節の手数は、MRV の走査に (覆われていない要素の数) ×
// ceil(R / 64) 語のビット積と popcount、下界 1 に R × ceil(m / 64) 語の走査、下界 2 に (詰め込んだ要素の候補の
// 数) × ceil(m / 64) 語を 2 通りの順で。時間は最悪で指数時間。作業領域は、2 本の表に (m × ceil(R / 64) + R × ceil(m / 64)) 語と、
// 探索の深さ (高々 min(m, R)) ごとに ceil(m / 64) + 2 × ceil(R / 64) 語ほど。
namespace min_set_cover_internal {
[[gnu::always_inline]] inline int popcount_bits(const std::uint64_t* a, int w) {
 int s= 0;
 for(int i= 0; i < w; ++i) s+= __builtin_popcountll(a[i]);
 return s;
}
}  // namespace min_set_cover_internal
inline std::optional<std::vector<int>> minimum_set_cover(int m, const std::vector<std::vector<int>>& sets) {
 assert(m >= 0);
 const int S= int(sets.size());
 std::vector<int> seen(m, -1);
 for(int i= 0; i < S; ++i)
  for(int e: sets[i]) {
   assert(0 <= e && e < m && seen[e] != i);
   seen[e]= i;
  }
 if(m == 0) return std::vector<int>{};
 const int Wm= (m + 63) >> 6;
 // 空でない集合の要素のビット列を作り、大きさの大きい順 (同じ大きさは番号の小さい順) に並べる。
 std::vector<std::uint64_t> raw(std::size_t(S) * Wm, 0);
 std::vector<int> rsize(S, 0);
 std::vector<int> order;
 order.reserve(S);
 for(int i= 0; i < S; ++i) {
  if(sets[i].empty()) continue;
  std::uint64_t* r= raw.data() + std::size_t(i) * Wm;
  for(int e: sets[i]) r[e >> 6]|= std::uint64_t(1) << (e & 63);
  rsize[i]= int(sets[i].size());
  order.push_back(i);
 }
 std::sort(order.begin(), order.end(), [&](int a, int b) { return rsize[a] != rsize[b] ? rsize[a] > rsize[b] : a < b; });
 // ほかの集合に含まれる集合を外す。order は大きさの降順なので、前にある集合だけを見る。
 std::vector<int> kept;
 kept.reserve(order.size());
 for(int idx= 0; idx < int(order.size()); ++idx) {
  const int i= order[idx];
  const std::uint64_t* ri= raw.data() + std::size_t(i) * Wm;
  bool dominated= false;
  for(int prev= 0; prev < idx && !dominated; ++prev) {
   const int j= order[prev];
   if(rsize[j] < rsize[i]) break;
   const std::uint64_t* rj= raw.data() + std::size_t(j) * Wm;
   bool sub= true;
   for(int w= 0; w < Wm && sub; ++w) sub= (ri[w] & ~rj[w]) == 0;
   if(sub) dominated= true;
  }
  if(!dominated) kept.push_back(i);
 }
 const int R= int(kept.size());
 if(R == 0) return std::nullopt;
 const int Wr= (R + 63) >> 6;
 std::vector<int> orig(R);
 std::vector<std::uint64_t> se(std::size_t(R) * Wm, 0);
 for(int r= 0; r < R; ++r) {
  orig[r]= kept[r];
  const std::uint64_t* src= raw.data() + std::size_t(kept[r]) * Wm;
  std::copy(src, src + Wm, se.data() + std::size_t(r) * Wm);
 }
 std::vector<std::uint64_t>().swap(raw);
 std::vector<std::uint64_t> es(std::size_t(m) * Wr, 0);
 for(int r= 0; r < R; ++r) {
  const std::uint64_t* sr= se.data() + std::size_t(r) * Wm;
  for(int w= 0; w < Wm; ++w)
   for(std::uint64_t x= sr[w]; x; x&= x - 1) {
    const int e= (w << 6) + __builtin_ctzll(x);
    es[std::size_t(e) * Wr + (r >> 6)]|= std::uint64_t(1) << (r & 63);
   }
 }
 for(int e= 0; e < m; ++e)
  if(min_set_cover_internal::popcount_bits(es.data() + std::size_t(e) * Wr, Wr) == 0) return std::nullopt;
 // 貪欲な被覆で最初の上界を作る。新たに覆う要素がいちばん多い集合を選ぶ貪欲と、覆える残りの
 // 集合が少ない要素を重く見る貪欲 (重みは残りの候補の数の逆数) の 2 つを作り、少ないほうを使う。
 std::vector<int> greedy;
 {
  std::vector<std::uint64_t> covered(Wm, 0);
  std::vector<char> used(R, 0);
  int rem= m;
  while(rem > 0) {
   int br= -1, bg= 0;
   for(int r= 0; r < R; ++r) {
    if(used[r]) continue;
    const std::uint64_t* sr= se.data() + std::size_t(r) * Wm;
    int g= 0;
    for(int w= 0; w < Wm; ++w) g+= __builtin_popcountll(sr[w] & ~covered[w]);
    if(g > bg) bg= g, br= r;
   }
   if(br < 0) break;
   used[br]= 1;
   const std::uint64_t* sr= se.data() + std::size_t(br) * Wm;
   for(int w= 0; w < Wm; ++w) covered[w]|= sr[w];
   greedy.push_back(br);
   rem-= bg;
  }
  std::vector<std::uint64_t> avail(Wr);
  for(int w= 0; w < Wr; ++w) avail[w]= ~std::uint64_t(0);
  if(R & 63) avail[Wr - 1]= (std::uint64_t(1) << (R & 63)) - 1;
  std::fill(covered.begin(), covered.end(), 0);
  std::vector<long long> weight(m);
  std::vector<int> g2;
  rem= m;
  while(rem > 0) {
   for(int w= 0; w < Wm; ++w) {
    std::uint64_t x= ~covered[w];
    if(w == Wm - 1 && (m & 63)) x&= (std::uint64_t(1) << (m & 63)) - 1;
    for(; x; x&= x - 1) {
     const int e= (w << 6) + __builtin_ctzll(x);
     const std::uint64_t* ce= es.data() + std::size_t(e) * Wr;
     int k= 0;
     for(int t= 0; t < Wr; ++t) k+= __builtin_popcountll(ce[t] & avail[t]);
     weight[e]= k > 0 ? (1LL << 40) / k : 0;
    }
   }
   int br= -1;
   long long bs= 0;
   for(int r= 0; r < R; ++r) {
    if(!((avail[r >> 6] >> (r & 63)) & 1)) continue;
    const std::uint64_t* sr= se.data() + std::size_t(r) * Wm;
    long long score= 0;
    for(int w= 0; w < Wm; ++w)
     for(std::uint64_t x= sr[w] & ~covered[w]; x; x&= x - 1) score+= weight[(w << 6) + __builtin_ctzll(x)];
    if(score > bs) bs= score, br= r;
   }
   if(br < 0) break;
   avail[br >> 6]&= ~(std::uint64_t(1) << (br & 63));
   const std::uint64_t* sr= se.data() + std::size_t(br) * Wm;
   int gain= 0;
   for(int w= 0; w < Wm; ++w) {
    gain+= __builtin_popcountll(sr[w] & ~covered[w]);
    covered[w]|= sr[w];
   }
   g2.push_back(br);
   rem-= gain;
  }
  if(g2.size() < greedy.size()) greedy.swap(g2);
 }
 int best= int(greedy.size());
 std::vector<int> best_sol;
 best_sol.reserve(best);
 for(int r: greedy) best_sol.push_back(orig[r]);
 const int maxd= std::min(m, R) + 2;
 std::vector<std::uint64_t> act(std::size_t(maxd) * Wr), unc(std::size_t(maxd) * Wm);
 std::vector<std::uint64_t> excl(std::size_t(maxd) * Wr), lbre(Wm), lbr2(Wm), lbconf(Wm);
 std::vector<std::vector<std::pair<int, int>>> cand_stack(maxd);
 std::vector<int> chosen;
 chosen.reserve(best);
 {
  std::uint64_t* a= act.data();
  for(int w= 0; w < Wr; ++w) a[w]= ~std::uint64_t(0);
  if(R & 63) a[Wr - 1]= (std::uint64_t(1) << (R & 63)) - 1;
  std::uint64_t* u= unc.data();
  for(int w= 0; w < Wm; ++w) u[w]= ~std::uint64_t(0);
  if(m & 63) u[Wm - 1]= (std::uint64_t(1) << (m & 63)) - 1;
 }
 auto dfs= [&](auto&& self, int depth, int c) -> void {
  int d= depth;
  const std::size_t c0= chosen.size();
  for(;;) {
   const std::uint64_t* a= act.data() + std::size_t(d) * Wr;
   const std::uint64_t* u= unc.data() + std::size_t(d) * Wm;
   bool any= false;
   for(int w= 0; w < Wm; ++w) any= any || u[w];
   if(!any) {
    if(c < best) {
     best= c;
     best_sol.clear();
     for(int r: chosen) best_sol.push_back(orig[r]);
    }
    break;
   }
   if(c >= best) break;
   // MRV: 覆われていない要素のうち、覆える残りの集合がいちばん少ない要素を探す。
   int be= -1, bc= 0x7fffffff;
   bool dead= false, one= false;
   for(int w= 0; w < Wm && !dead && !one; ++w)
    for(std::uint64_t x= u[w]; x; x&= x - 1) {
     const int e= (w << 6) + __builtin_ctzll(x);
     const std::uint64_t* ce= es.data() + std::size_t(e) * Wr;
     int k= 0;
     for(int t= 0; t < Wr; ++t) k+= __builtin_popcountll(ce[t] & a[t]);
     if(k == 0) {
      dead= true;
      break;
     }
     if(k < bc) {
      bc= k, be= e;
      if(k == 1) {
       one= true;
       break;
      }
     }
    }
   if(dead) break;
   if(one) {
    // 1 つの集合でしか覆えない要素は、その集合を選ぶ (強制選択)。
    const std::uint64_t* ce= es.data() + std::size_t(be) * Wr;
    int r= -1;
    for(int t= 0; t < Wr && r < 0; ++t)
     if(std::uint64_t x= ce[t] & a[t]) r= (t << 6) + __builtin_ctzll(x);
    if(c + 1 >= best) break;
    ++c;
    std::uint64_t* na= act.data() + std::size_t(d + 1) * Wr;
    std::copy(a, a + Wr, na);
    na[r >> 6]&= ~(std::uint64_t(1) << (r & 63));
    std::uint64_t* nu= unc.data() + std::size_t(d + 1) * Wm;
    const std::uint64_t* sr= se.data() + std::size_t(r) * Wm;
    for(int t= 0; t < Wm; ++t) nu[t]= u[t] & ~sr[t];
    chosen.push_back(r);
    ++d;
    continue;
   }
   // 下界 1: 覆われていない要素の数を、残っている集合が覆える要素の数の最大で割って切り上げたもの。
   int maxg= 0;
   for(int t= 0; t < Wr; ++t)
    for(std::uint64_t x= a[t]; x; x&= x - 1) {
     const int r= (t << 6) + __builtin_ctzll(x);
     const std::uint64_t* sr= se.data() + std::size_t(r) * Wm;
     int g= 0;
     for(int w= 0; w < Wm; ++w) g+= __builtin_popcountll(sr[w] & u[w]);
     if(g > maxg) maxg= g;
    }
   int ucnt= 0;
   for(int w= 0; w < Wm; ++w) ucnt+= __builtin_popcountll(u[w]);
   int lb= (ucnt + maxg - 1) / maxg;
   if(c + lb >= best) break;
   // 下界 2: 互いに同じ残りの集合で覆えない要素を貪欲に詰め込む。最初に MRV の要素を詰め、
   // 続けて残りの要素を添字の小さい順に詰めた数と、大きい順に詰めた数の大きいほうを使う。
   if(c + 1 >= best) break;
   std::copy(u, u + Wm, lbre.begin());
   {
    const std::uint64_t* ce= es.data() + std::size_t(be) * Wr;
    std::fill(lbconf.begin(), lbconf.end(), 0);
    for(int t= 0; t < Wr; ++t)
     for(std::uint64_t x= ce[t] & a[t]; x; x&= x - 1) {
      const int r= (t << 6) + __builtin_ctzll(x);
      const std::uint64_t* sr= se.data() + std::size_t(r) * Wm;
      for(int w= 0; w < Wm; ++w) lbconf[w]|= sr[w];
     }
    for(int w= 0; w < Wm; ++w) lbre[w]&= ~lbconf[w];
   }
   std::copy(lbre.begin(), lbre.end(), lbr2.begin());
   int pack= 1;
   for(;;) {
    int e= -1;
    for(int w= 0; w < Wm && e < 0; ++w)
     if(lbre[w]) e= (w << 6) + __builtin_ctzll(lbre[w]);
    if(e < 0) break;
    ++pack;
    if(c + pack >= best) break;
    const std::uint64_t* ce= es.data() + std::size_t(e) * Wr;
    std::fill(lbconf.begin(), lbconf.end(), 0);
    for(int t= 0; t < Wr; ++t)
     for(std::uint64_t x= ce[t] & a[t]; x; x&= x - 1) {
      const int r= (t << 6) + __builtin_ctzll(x);
      const std::uint64_t* sr= se.data() + std::size_t(r) * Wm;
      for(int w= 0; w < Wm; ++w) lbconf[w]|= sr[w];
     }
    for(int w= 0; w < Wm; ++w) lbre[w]&= ~lbconf[w];
   }
   if(pack > lb) lb= pack;
   if(c + lb >= best) break;
   pack= 1;
   for(;;) {
    int e= -1;
    for(int w= Wm - 1; w >= 0 && e < 0; --w)
     if(lbr2[w]) e= (w << 6) + 63 - __builtin_clzll(lbr2[w]);
    if(e < 0) break;
    ++pack;
    if(c + pack >= best) break;
    const std::uint64_t* ce= es.data() + std::size_t(e) * Wr;
    std::fill(lbconf.begin(), lbconf.end(), 0);
    for(int t= 0; t < Wr; ++t)
     for(std::uint64_t x= ce[t] & a[t]; x; x&= x - 1) {
      const int r= (t << 6) + __builtin_ctzll(x);
      const std::uint64_t* sr= se.data() + std::size_t(r) * Wm;
      for(int w= 0; w < Wm; ++w) lbconf[w]|= sr[w];
     }
    for(int w= 0; w < Wm; ++w) lbr2[w]&= ~lbconf[w];
   }
   if(pack > lb) lb= pack;
   if(c + lb >= best) break;
   // 候補: MRV の要素を覆う残りの集合。利得の大きい順、同じなら番号の小さい順に並べる。
   const std::uint64_t* ce= es.data() + std::size_t(be) * Wr;
   auto& cand= cand_stack[d];
   cand.clear();
   for(int t= 0; t < Wr; ++t)
    for(std::uint64_t x= ce[t] & a[t]; x; x&= x - 1) {
     const int r= (t << 6) + __builtin_ctzll(x);
     const std::uint64_t* sr= se.data() + std::size_t(r) * Wm;
     int g= 0;
     for(int w= 0; w < Wm; ++w) g+= __builtin_popcountll(sr[w] & u[w]);
     cand.push_back({r, g});
    }
   std::sort(cand.begin(), cand.end(), [](const auto& x, const auto& y) {
    return x.second != y.second ? x.second > y.second : x.first < y.first;
   });
   // 残りの覆いが、前に残した候補に含まれる候補は試さない。
   int keep= 0;
   for(int i= 0; i < int(cand.size()); ++i) {
    const std::uint64_t* si= se.data() + std::size_t(cand[i].first) * Wm;
    bool dominated= false;
    for(int j= 0; j < keep && !dominated; ++j) {
     const std::uint64_t* sj= se.data() + std::size_t(cand[j].first) * Wm;
     bool sub= true;
     for(int w= 0; w < Wm && sub; ++w) sub= (si[w] & u[w] & ~sj[w]) == 0;
     if(sub) dominated= true;
    }
    if(!dominated) cand[keep++]= cand[i];
   }
   cand.resize(keep);
   std::uint64_t* ex= excl.data() + std::size_t(d) * Wr;
   std::fill(ex, ex + Wr, 0);
   for(int i= 0; i < keep; ++i) {
    if(c + 1 >= best) break;
    const int r= cand[i].first;
    std::uint64_t* na= act.data() + std::size_t(d + 1) * Wr;
    for(int t= 0; t < Wr; ++t) na[t]= a[t] & ~ex[t];
    na[r >> 6]&= ~(std::uint64_t(1) << (r & 63));
    std::uint64_t* nu= unc.data() + std::size_t(d + 1) * Wm;
    const std::uint64_t* sr= se.data() + std::size_t(r) * Wm;
    for(int t= 0; t < Wm; ++t) nu[t]= u[t] & ~sr[t];
    chosen.push_back(r);
    self(self, d + 1, c + 1);
    chosen.pop_back();
    ex[r >> 6]|= std::uint64_t(1) << (r & 63);
   }
   break;
  }
  while(chosen.size() > c0) chosen.pop_back();
 };
 dfs(dfs, 0, 0);
 std::sort(best_sol.begin(), best_sol.end());
 return best_sol;
}
