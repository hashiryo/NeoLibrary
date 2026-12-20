#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/util/splitmix64.hpp"
// 無向グラフ (n 頂点、辺の並び es) の最大カットの大きさ (辺の数) を返す。頂点を 2 つの集合に分けたとき、両方にまたがる辺の数の
// 最大を求める。頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び (EdgeRange)。自己ループは無視し、多重辺は 1 本として扱う。
// 端点が 0 <= v < n の外なら assert で止まる。n = 0 なら 0 を返す。返すのは値だけで、分け方 (頂点の集合) は返さない。
// 算法は厳密な分枝限定。次の還元と上界を使う。
// - 次数 0 の頂点を除く。次数 1 の頂点 v (隣 u) は、v を u と反対側に置く最適解があるので、辺 (u, v) を切り離して答えに 1 を足す。
// - 残りを連結成分に分け、成分ごとに解いて足す。二部グラフの成分はすべての辺をまたがせられるので辺の数をそのまま足す。
// - 分枝は、各成分の頂点を次数の大きい順に並べた固定の順で行う。頂点 v を側 0 と側 1 の両方に置いた子に分かれ、根では対称性から
//   最初の頂点を側 0 に固定して枝を半分にする。
// - 上界は、割り当てた頂点の間のカット cur、未割り当ての頂点 u ごとの「割り当てた側への辺で得られる最大 max(cnt0, cnt1)」の和 S、
//   未割り当てどうしの辺の数 EU から、cur + S + EU を取る。前処理で辺素なクリークの詰め合わせを作り、クリーク K_k の残りの
//   頂点数を r とすると、K_k の中の残りの辺 C(r, 2) 本のうちまたげるのは floor(r^2 / 4) 本以下なので、差 g(r) = floor((r - 1)^2 / 4)
//   を詰め合わせ全体で EU から引く。詰め合わせは K_5 以上を次数の小さい頂点から貪欲に見つけ、残った辺からは辺素な三角形を貪欲に
//   加える。未割り当ての頂点は固定の順の接尾辞なので、節約の和は深さだけで決まり、前処理で深さごとに前計算する。
//   また、どんな n 頂点のグラフのカットも floor(n^2 / 4) 本以下である (Turán の定理) ので、これでも抑える。
// - 最初の下界は、固定の種の乱数 (splitmix64) で作った割り当てから、1 頂点の反転でカットが増える限り反転し、少し乱して繰り返す
//   局所探索で求める。同じ入力なら答えも探索の順も同じになる。
// 最悪は 2^n の手数。木や二部グラフ (次数 1 の還元と二部性の判定で解ける形) は n が大きくても O(n + m) で解ける。密な一般のグラフの
// 目安は n <= 40 ほど。作業領域は、成分の隣接のビット列が n * ceil(n / 64) 語 (n = 40 で 1.3 KB、n = 1000 で 125 KB)、順の接尾辞の
// ビット列 (n + 1) * ceil(n / 64) 語、クリークの詰め合わせ (頂点数が 512 以下の成分のときだけ作る) と、未割り当ての頂点ごとの数の列。
namespace max_cut_internal {
using u64= unsigned long long;
// 固定の種で 1 頂点反転の局所探索を行い、得られたカットの大きさの最大を返す。下界に使う。
inline int local_search(int n, const std::vector<std::vector<int>>& nbr) {
 constexpr int kRestarts= 8, kPerturb= 8;
 splitmix64_internal::SplitMix64 rng(0x243f6a8885a308d3ull);
 std::vector<char> side(n);
 int best= 0;
 for(int it= 0; it < kRestarts; ++it) {
  for(int i= 0; i < n; ++i) side[i]= char(rng.next() & 1);
  int cut= 0;
  for(int u= 0; u < n; ++u)
   if(side[u])
    for(int v: nbr[u])
     if(!side[v]) ++cut;
  auto optimize= [&]() {
   bool improved= true;
   while(improved) {
    improved= false;
    for(int v= 0; v < n; ++v) {
     int same= 0, diff= 0;
     for(int u: nbr[v]) (side[u] == side[v] ? same : diff)++;
     if(same > diff) side[v]^= 1, cut+= same - diff, improved= true;
    }
   }
  };
  optimize();
  if(cut > best) best= cut;
  for(int k= 0; k < kPerturb; ++k) {
   const int f= 1 + int(rng.next() % 3);
   for(int t= 0; t < f; ++t) {
    const int v= int(rng.next() % u64(n));
    int same= 0, diff= 0;
    for(int u: nbr[v]) (side[u] == side[v] ? same : diff)++;
    side[v]^= 1, cut+= same - diff;
   }
   optimize();
   if(cut > best) best= cut;
  }
 }
 return best;
}
// クリーク K_r の残りの辺 C(r, 2) 本のうち、またげる本数の上界 floor(r^2 / 4) との差。
inline int clique_saving(int r) { return r <= 1 ? 0 : ((r - 1) * (r - 1)) / 4; }
// 1 つの連結成分 (頂点 0..n-1、辺の隣接リスト nbr) の最大カットを求める。W は 1 行の語数で、1 なら 1 語の経路にし、0 なら実行時に決める。
template <int W>
class ComponentSolver {
 static constexpr int kClqLimit= 512;
 static constexpr int kClqMin= 5;
 const int n, w, m;
 std::vector<u64> adj;      // n 行 × w 語の隣接のビット列
 std::vector<int> order;    // 分枝の順 (次数の大きい順、同じなら番号の小さい順)
 std::vector<u64> suffix;   // (n + 1) 行 × w 語。suffix[d] は order[d..n-1] の頂点のビット列
 std::vector<int> cnt0, cnt1;
 std::vector<std::vector<int>> clq_of;  // 頂点を含むクリークの番号
 std::vector<int> saving;               // saving[d] は深さ d の未割り当て (suffix[d]) での節約の和
 int best;
 [[gnu::always_inline]] int nwords() const { return W == 1 ? 1 : w; }
 // 割り当てた頂点の側の数 a0, a1 から、floor(n^2 / 4) の上界を区間 [a0, n - a1] で抑えたもの。
 [[gnu::always_inline]] int turan_bound(int a0, int a1) const {
  const int lo= a0, hi= n - a1, mid= n >> 1;
  const int s= mid < lo ? lo : (mid > hi ? hi : mid);
  return s * (n - s);
 }
 // 辺素なクリークの詰め合わせを作る。頂点を次数の小さい順に見て、辺 (u, v) から残りの辺の上で次数が最小の頂点を選びながら
 // 極大クリークに広げ、K_5 以上のものだけを取る。残った辺からは辺素な三角形を貪欲に加える。
 // 深さ d の未割り当ては suffix[d] なので、節約の和は頂点を順に足していって前計算できる。
 void build_cliques(const std::vector<std::vector<int>>& nbr) {
  saving.assign(n + 1, 0);
  if(n > kClqLimit) return;
  clq_of.assign(n, {});
  std::vector<int> vorder(n), clq_size;
  for(int i= 0; i < n; ++i) vorder[i]= i;
  std::sort(vorder.begin(), vorder.end(), [&](int a, int b) {
   const std::size_t da= nbr[a].size(), db= nbr[b].size();
   return da != db ? da < db : a < b;
  });
  std::vector<u64> avail= adj;
  auto avail_edge= [&](int a, int b) {
   return (avail[std::size_t(a) * w + (b >> 6)] >> (b & 63)) & 1;
  };
  auto remove_edge= [&](int a, int b) {
   avail[std::size_t(a) * w + (b >> 6)]&= ~(u64(1) << (b & 63));
   avail[std::size_t(b) * w + (a >> 6)]&= ~(u64(1) << (a & 63));
  };
  auto add_clique= [&](const std::vector<int>& members) {
   const int id= int(clq_size.size());
   clq_size.push_back(int(members.size()));
   for(int x: members) clq_of[x].push_back(id);
   for(std::size_t a= 0; a < members.size(); ++a)
    for(std::size_t b= a + 1; b < members.size(); ++b) remove_edge(members[a], members[b]);
  };
  std::vector<u64> cand(w);
  std::vector<int> members;
  for(int u: vorder)
   for(int v: vorder) {
    if(v <= u || !avail_edge(u, v)) continue;
    members.assign({u, v});
    for(int k= 0; k < nwords(); ++k) cand[k]= avail[std::size_t(u) * w + k] & avail[std::size_t(v) * w + k];
    for(int k= nwords(); k < w; ++k) cand[k]= 0;
    while(true) {
     int x= -1, bscore= 1 << 30;
     for(int k= 0; k < nwords(); ++k)
      for(u64 z= cand[k]; z; z&= z - 1) {
       const int c= (k << 6) + __builtin_ctzll(z);
       int deg= 0;
       for(int q= 0; q < nwords(); ++q) deg+= __builtin_popcountll(avail[std::size_t(c) * w + q]);
       if(deg < bscore || (deg == bscore && (x < 0 || c < x))) bscore= deg, x= c;
      }
     if(x < 0) break;
     members.push_back(x);
     for(int k= 0; k < nwords(); ++k) cand[k]&= avail[std::size_t(x) * w + k];
    }
    if(int(members.size()) >= kClqMin) add_clique(members);
   }
  // 残った辺から辺素な三角形を作り、K_3 のクリークとして加える。
  for(int u= 0; u < n; ++u)
   for(int v= u + 1; v < n; ++v) {
    if(!avail_edge(u, v)) continue;
    int x= -1;
    for(int k= 0; k < nwords(); ++k)
     if(u64 c= avail[std::size_t(u) * w + k] & avail[std::size_t(v) * w + k]) {
      x= (k << 6) + __builtin_ctzll(c);
      break;
     }
    if(x < 0) continue;
    members.assign({u, v, x});
    add_clique(members);
   }
  std::vector<int> rem(clq_size.size(), 0);
  int cur= 0;
  for(int d= n - 1; d >= 0; --d) {
   for(int id: clq_of[order[d]]) {
    const int r= rem[id];
    cur+= clique_saving(r + 1) - clique_saving(r);
    rem[id]= r + 1;
   }
   saving[d]= cur;
  }
 }
 // 深さ d の節。order[0..d-1] は割り当て済みで、未割り当ては suffix[d]。cur は割り当てた頂点の間のカット、
 // S は未割り当ての頂点ごとの max(cnt0, cnt1) の和、EU は未割り当てどうしの辺の数。
 void dfs(int d, int cur, int S, int EU, int a0, int a1) {
  int ub= cur + S + EU - saving[d];
  const int tb= turan_bound(a0, a1);
  if(tb < ub) ub= tb;
  if(ub <= best) return;
  if(EU == 0) {
   if(cur + S > best) best= cur + S;
   return;
  }
  const int v= order[d];
  const u64* av= adj.data() + std::size_t(v) * w;
  const u64* U2= suffix.data() + std::size_t(d + 1) * w;
  int bd= 0;
  if constexpr(W == 1) bd= __builtin_popcountll(av[0] & U2[0]);
  else
   for(int k= 0; k < w; ++k) bd+= __builtin_popcountll(av[k] & U2[k]);
  const int newEU= EU - bd;
  const int newS= S - (cnt0[v] > cnt1[v] ? cnt0[v] : cnt1[v]);
  const int first= cnt1[v] >= cnt0[v] ? 0 : 1;
  for(int it= 0; it < 2; ++it) {
   const int s= it == 0 ? first : 1 - first;
   const int ncur= cur + (s == 0 ? cnt1[v] : cnt0[v]);
   int* cs= s == 0 ? cnt0.data() : cnt1.data();
   int deltaS= 0;
   if constexpr(W == 1) {
    const u64 nb= av[0] & U2[0];
    for(u64 x= nb; x; x&= x - 1) {
     const int u= __builtin_ctzll(x);
     const int before= cnt0[u] > cnt1[u] ? cnt0[u] : cnt1[u];
     ++cs[u];
     deltaS+= (cnt0[u] > cnt1[u] ? cnt0[u] : cnt1[u]) - before;
    }
    dfs(d + 1, ncur, newS + deltaS, newEU, a0 + (s == 0), a1 + (s == 1));
    for(u64 x= nb; x; x&= x - 1) --cs[__builtin_ctzll(x)];
   } else {
    for(int k= 0; k < w; ++k)
     for(u64 x= av[k] & U2[k]; x; x&= x - 1) {
      const int u= (k << 6) + __builtin_ctzll(x);
      const int before= cnt0[u] > cnt1[u] ? cnt0[u] : cnt1[u];
      ++cs[u];
      deltaS+= (cnt0[u] > cnt1[u] ? cnt0[u] : cnt1[u]) - before;
     }
    dfs(d + 1, ncur, newS + deltaS, newEU, a0 + (s == 0), a1 + (s == 1));
    for(int k= 0; k < w; ++k)
     for(u64 x= av[k] & U2[k]; x; x&= x - 1) --cs[(k << 6) + __builtin_ctzll(x)];
   }
  }
 }
public:
 ComponentSolver(int n_, const std::vector<std::vector<int>>& nbr)
     : n(n_), w(W == 1 ? 1 : (n_ + 63) >> 6), m([&] {
        int s= 0;
        for(auto& a: nbr) s+= int(a.size());
        return s / 2;
       }()),
       adj(std::size_t(n_) * w), order(n), suffix(std::size_t(n_ + 1) * w), cnt0(n), cnt1(n) {
  for(int u= 0; u < n; ++u)
   for(int v: nbr[u]) adj[std::size_t(u) * w + (v >> 6)]|= u64(1) << (v & 63);
  for(int i= 0; i < n; ++i) order[i]= i;
  std::sort(order.begin(), order.end(), [&](int a, int b) {
   const std::size_t da= nbr[a].size(), db= nbr[b].size();
   return da != db ? da > db : a < b;
  });
  for(int d= n - 1; d >= 0; --d) {
   u64* dst= suffix.data() + std::size_t(d) * w;
   const u64* src= suffix.data() + std::size_t(d + 1) * w;
   for(int k= 0; k < nwords(); ++k) dst[k]= src[k];
   const int v= order[d];
   dst[v >> 6]|= u64(1) << (v & 63);
  }
  build_cliques(nbr);
 }
 int run(int lb) {
  best= lb;
  const int v0= order[0];
  int deg0= 0;
  for(int k= 0; k < nwords(); ++k) deg0+= __builtin_popcountll(adj[std::size_t(v0) * w + k]);
  for(int k= 0; k < nwords(); ++k)
   for(u64 x= adj[std::size_t(v0) * w + k]; x; x&= x - 1) ++cnt0[(k << 6) + __builtin_ctzll(x)];
  dfs(1, 0, deg0, m - deg0, 1, 0);
  return best;
 }
};
// 1 つの連結成分の最大カットの大きさ。
inline int solve_component(int n, const std::vector<std::vector<int>>& nbr) {
 if(n <= 1) return 0;
 const int lb= local_search(n, nbr);
 if(n <= 64) {
  ComponentSolver<1> solver(n, nbr);
  return solver.run(lb);
 }
 ComponentSolver<0> solver(n, nbr);
 return solver.run(lb);
}
}  // namespace max_cut_internal
// 無向グラフ (n 頂点、辺の並び es) の最大カットの大きさ (辺の数) を返す。
template <EdgeRange Es>
int max_cut(int n, const Es& es) {
 using max_cut_internal::u64;
 assert(n >= 0);
 if(n == 0) return 0;
 std::vector<std::vector<int>> nbr(n);
 for(const auto& e: es) {
  const auto& [a0, b0]= e;
  const int a= int(a0), b= int(b0);
  assert(0 <= a && a < n && 0 <= b && b < n);
  if(a == b) continue;
  nbr[a].push_back(b), nbr[b].push_back(a);
 }
 for(int v= 0; v < n; ++v) {
  auto& a= nbr[v];
  std::sort(a.begin(), a.end());
  a.erase(std::unique(a.begin(), a.end()), a.end());
 }
 // 次数 0 と 1 の頂点の還元。
 std::vector<char> alive(n, 1);
 std::vector<int> deg(n);
 for(int v= 0; v < n; ++v) deg[v]= int(nbr[v].size());
 int ans= 0;
 std::vector<int> stk;
 for(int v= 0; v < n; ++v)
  if(deg[v] <= 1) stk.push_back(v);
 while(!stk.empty()) {
  const int v= stk.back();
  stk.pop_back();
  if(!alive[v] || deg[v] > 1) continue;
  if(deg[v] == 0) {
   alive[v]= 0;
   continue;
  }
  int u= -1;
  for(int x: nbr[v])
   if(alive[x]) {
    u= x;
    break;
   }
  assert(u >= 0);
  alive[v]= 0, deg[v]= 0;
  ++ans, --deg[u];
  if(deg[u] <= 1) stk.push_back(u);
 }
 // 連結成分に分け、成分ごとに解く。
 std::vector<char> vis(n, 0);
 std::vector<int> comp, idx(n, -1), q;
 for(int s= 0; s < n; ++s) {
  if(!alive[s] || deg[s] == 0 || vis[s]) continue;
  comp.clear(), q.clear();
  vis[s]= 1, q.push_back(s);
  for(std::size_t i= 0; i < q.size(); ++i) {
   const int v= q[i];
   comp.push_back(v);
   for(int x: nbr[v])
    if(alive[x] && !vis[x]) vis[x]= 1, q.push_back(x);
  }
  std::sort(comp.begin(), comp.end());
  const int k= int(comp.size());
  for(int i= 0; i < k; ++i) idx[comp[i]]= i;
  std::vector<std::vector<int>> cadj(k);
  long long e2= 0;
  for(int i= 0; i < k; ++i)
   for(int x: nbr[comp[i]])
    if(alive[x] && idx[x] >= 0) cadj[i].push_back(idx[x]);
  for(int i= 0; i < k; ++i) e2+= (long long)cadj[i].size();
  const int edges= int(e2 / 2);
  // 二部性の判定。二部グラフならすべての辺をまたがせられる。
  std::vector<int> color(k, -1);
  bool bip= true;
  for(int i= 0; i < k && bip; ++i) {
   if(color[i] >= 0) continue;
   color[i]= 0;
   std::vector<int> qq= {i};
   for(std::size_t qi= 0; qi < qq.size() && bip; ++qi) {
    const int v= qq[qi];
    for(int x: cadj[v]) {
     if(color[x] < 0) color[x]= color[v] ^ 1, qq.push_back(x);
     else if(color[x] == color[v]) {
      bip= false;
      break;
     }
    }
   }
  }
  ans+= bip ? edges : max_cut_internal::solve_component(k, cadj);
  for(int i= 0; i < k; ++i) idx[comp[i]]= -1;
 }
 return ans;
}
