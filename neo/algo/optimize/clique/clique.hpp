#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフの最大クリーク、最大独立集合、最小頂点被覆、クリークの列挙。頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び
// (EdgeRange)。自己ループは無視し、多重辺は 1 本として扱う。
// - max_clique(n, es): 最大クリークを 1 つ返す。
// - max_independent_set(n, es): 最大独立集合を 1 つ返す (補グラフの最大クリーク)。
// - min_vertex_cover(n, es): 最小頂点被覆を 1 つ返す (最大独立集合の補集合)。
// - enumerate_cliques(n, es, out): 空でないクリークを 1 つずつ out(clique) に渡す。
// 隣接は頂点ごとに ceil(n / 128) 語の 128 bit の bitset で持つ。最大クリークは、候補を次数の大きい順に貪欲彩色して色を振り、
// 色の数と今のクリークの大きさの和が最良を超えない枝を切る分枝限定 (Tomita の MCS) で求める。作業領域は n * ceil(n / 128) 語
// (n = 300 で 15 KB、n = 5000 で 3.2 MB、n = 20000 で 50 MB)。クリークの列挙は、次数の小さい頂点から順に外していく
// (縮退の順) 順で、外す頂点を必ず含むクリークだけを深さ優先で作るので、どのクリークも 1 回だけ出る。
// 計算量は最悪 2^n だが、今の Library の graph/CliqueProblem.hpp と同じ核で、procon-judge の 4 問 (n <= 300) を同じ程度の速さで解く。
namespace clique_internal {
using u128= __uint128_t;
using u64= unsigned long long;
// 1 行 w 語の bitset a の、頂点 v の行の先頭。
[[gnu::always_inline]] inline const u128* row(const std::vector<u128>& a, int w, int v) { return a.data() + std::size_t(v) * w; }
// 1 行の 1 の数。
[[gnu::always_inline]] inline int count_row(const u128* a, int w) {
 int c= 0;
 for(int i= 0; i < w; ++i) c+= __builtin_popcountll(u64(a[i] >> 64)) + __builtin_popcountll(u64(a[i]));
 return c;
}
// 辺の並びから隣接の bitset を組む。自己ループは無視し、多重辺は同じ辺として扱う。
template <EdgeRange Es> inline std::vector<u128> build(int n, const Es& es) {
 const int w= (n + 127) >> 7;
 std::vector<u128> adj(std::size_t(n) * w);
 for(const auto& e: es) {
  const auto& [a0, b0]= e;
  const int a= int(a0), b= int(b0);
  assert(0 <= a && a < n && 0 <= b && b < n);
  if(a == b) continue;
  adj[std::size_t(a) * w + (b >> 7)]|= u128(1) << (b & 127);
  adj[std::size_t(b) * w + (a >> 7)]|= u128(1) << (a & 127);
 }
 return adj;
}
// 隣接を補グラフの隣接に置き換える。自分自身のビットは変えない (自己ループは無い)。
inline void to_complement(std::vector<u128>& adj, int n, int w) {
 for(int u= n; u--;)
  for(int v= u; v--;) {
   adj[std::size_t(u) * w + (v >> 7)]^= u128(1) << (v & 127);
   adj[std::size_t(v) * w + (u >> 7)]^= u128(1) << (u & 127);
  }
}
// 最大クリークを 1 つ返す。今の Library の CliqueProblem::calc を、頂点の番号を int にして写したもの。
inline std::vector<int> calc(const std::vector<u128>& adj, int n, int w) {
 // 候補の頂点と、貪欲彩色で振った色 (0 から)。
 struct Item {
  int id, num;
 };
 std::vector<u128> buf;
 std::vector<int> deg(n), clique, cur;
 auto dfs= [&](auto& dfs, std::vector<Item>& rem) -> void {
  if(clique.size() < cur.size()) clique= cur;
  // 次数の大きい順に色を振る。色 c は、色 0 から c - 1 のどの仲間とも隣り合わない最初の色で、buf の色 c の区画に 1 を立てる。
  std::sort(rem.begin(), rem.end(), [&](Item l, Item r) { return deg[l.id] > deg[r.id]; });
  buf.assign(std::size_t(n + 1) * w, 0);
  for(Item& v: rem) {
   const std::size_t b= std::size_t(v.id) * w;
   std::size_t bb= 0;
   for(v.num= 0;; ++v.num, bb+= w) {
    bool any= 1;
    for(int i= 0; i < w; ++i) any&= !(adj[b + i] & buf[bb + i]);
    if(any) break;
   }
   buf[bb + (v.id >> 7)]|= u128(1) << (v.id & 127);
  }
  // 色の大きい頂点から選ぶ。色は彩色なので、残りの頂点のクリークは大きくても (最大の色) + 1 頂点しかない。
  std::sort(rem.begin(), rem.end(), [](Item l, Item r) { return l.num < r.num; });
  std::vector<Item> nrem;
  for(nrem.reserve(rem.size()); !rem.empty();) {
   const Item p= rem.back();
   if(std::size_t(p.num) + cur.size() < clique.size()) break;
   // p と隣り合う残りの頂点。p 自身のビットは 0 なので入らない。
   nrem.clear();
   const u128* a= row(adj, w, p.id);
   for(const Item u: rem)
    if((a[u.id >> 7] >> (u.id & 127)) & 1) nrem.push_back(u);
   // 次の呼び出しの彩色に使う次数を、nrem の中だけで数え直す。
   std::fill_n(buf.begin(), w, 0);
   for(const Item u: nrem) buf[u.id >> 7]|= u128(1) << (u.id & 127);
   for(const Item u: nrem) {
    const u128* b= row(adj, w, u.id);
    int cnt= 0;
    for(int i= 0; i < w; ++i) {
     const u128 t= buf[i] & b[i];
     cnt+= __builtin_popcountll(u64(t >> 64)) + __builtin_popcountll(u64(t));
    }
    deg[u.id]= cnt;
   }
   cur.push_back(p.id);
   dfs(dfs, nrem);
   cur.pop_back();
   rem.pop_back();
  }
 };
 std::vector<Item> nrem;
 nrem.reserve(n);
 for(int u= 0; u < n; ++u) {
  nrem.push_back(Item{u, 0});
  deg[u]= count_row(row(adj, w, u), w);
 }
 dfs(dfs, nrem);
 return clique;
}
}  // namespace clique_internal
// 最大クリークを 1 つ返す。頂点の並びは選んだ順で、番号の昇順ではない。
template <EdgeRange Es> inline std::vector<int> max_clique(int n, const Es& es) {
 using clique_internal::u128;
 return clique_internal::calc(clique_internal::build(n, es), n, (n + 127) >> 7);
}
// 最大独立集合を 1 つ返す。補グラフの最大クリーク。頂点の並びは選んだ順で、番号の昇順ではない。
template <EdgeRange Es> inline std::vector<int> max_independent_set(int n, const Es& es) {
 using clique_internal::u128;
 std::vector<u128> adj= clique_internal::build(n, es);
 clique_internal::to_complement(adj, n, (n + 127) >> 7);
 return clique_internal::calc(adj, n, (n + 127) >> 7);
}
// 最小頂点被覆を 1 つ返す。番号の昇順。大きさは n - (最大独立集合の大きさ) で、補集合が最大独立集合になる。
template <EdgeRange Es> inline std::vector<int> min_vertex_cover(int n, const Es& es) {
 using clique_internal::u128;
 std::vector<u128> adj= clique_internal::build(n, es);
 clique_internal::to_complement(adj, n, (n + 127) >> 7);
 const std::vector<int> ind= clique_internal::calc(adj, n, (n + 127) >> 7);
 std::vector<char> in(n, 0);
 for(const int v: ind) in[v]= 1;
 std::vector<int> ret;
 ret.reserve(std::size_t(n) - ind.size());
 for(int v= 0; v < n; ++v)
  if(!in[v]) ret.push_back(v);
 return ret;
}
// 空でないクリークを 1 つずつ out(clique) に渡す。clique は選んだ順で、番号の昇順ではない。空のクリークは渡さない。
template <EdgeRange Es, class F> inline void enumerate_cliques(int n, const Es& es, const F& out) {
 using clique_internal::u128;
 const int w= (n + 127) >> 7;
 const std::vector<u128> adj= clique_internal::build(n, es);
 std::vector<u128> buf;
 std::vector<int> deg(n), clique, nbd;
 for(int u= 0; u < n; ++u) deg[u]= clique_internal::count_row(clique_internal::row(adj, w, u), w);
 // 縮退の順に頂点を外す。外す頂点を必ず含むクリークを、外したあとも残る頂点の中の隣接だけから作る。
 int nn= 0;
 auto dfs= [&](auto& dfs, int k) -> void {
  out(clique);
  for(int i= k; i < nn; ++i) {
   const int v= nbd[i];
   const u128* a= clique_internal::row(adj, w, v);
   bool all= 1;
   for(int j= 0; j < w; ++j) all&= (a[j] & buf[j]) == buf[j];
   if(!all) continue;
   clique.push_back(v);
   buf[v >> 7]|= u128(1) << (v & 127);
   dfs(dfs, i + 1);
   clique.pop_back();
   buf[v >> 7]^= u128(1) << (v & 127);
  }
 };
 std::vector<char> unused(n, 1);
 for(int _= n; _--;) {
  int v= 0, min_d= n;
  for(int i= n; i--;)
   if(unused[i] && min_d > deg[i]) v= i, min_d= deg[i];
  clique.assign(1, v);
  buf.assign(w, 0);
  buf[v >> 7]|= u128(1) << (v & 127);
  nbd.clear();
  const u128* a= clique_internal::row(adj, w, v);
  for(int i= 0; i < n; ++i)
   if(((a[i >> 7] >> (i & 127)) & 1) & unused[i]) nbd.push_back(i);
  nn= int(nbd.size());
  dfs(dfs, 0);
  unused[v]= 0;
  for(const int u: nbd) --deg[u];
 }
}
