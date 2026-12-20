#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 大きさが k 以下の頂点被覆を 1 つ求める (FPT、パラメータ k)。頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び
// (EdgeRange)。頂点被覆とは、どの辺 {u, v} についても u か v を少なくとも 1 つ含む頂点の集合。大きさが k 以下の頂点被覆が
// あれば、その頂点の番号の列を返す (選んだ順で、昇順ではない)。無ければ std::nullopt。
// - 自己ループ (u == v) は無視し、多重辺は 1 本として扱う。端点が 0 <= v < n の外なら assert で止まる。
// - k < 0 なら std::nullopt。n = 0 なら空の列。辺が 1 本も無ければ k >= 0 で空の列。
// 算法は分枝と還元。根で次の還元を繰り返し、残りを kernel に縮めてから 2^k 分枝する。
// - 次数 1 の頂点 v (隣 u) が残っていれば、u を選ぶ。v を u に替えても被覆のままなので、u を含む最小の被覆がある。
// - 次数が k より大きい頂点 u は必ず選ぶ。u を選ばなければ u の隣をすべて選ぶことになり、k 個を超える。
// - 残った辺の数が k^2 を超えたら std::nullopt を返す (Buss の kernel)。残った辺の端点の次数は 2 以上 k 以下なので、
//   k 個の頂点で覆える辺は高々 k * k 本で、端点の数も k^2 以下。
// 分枝は、残った辺を 1 本選び、両端のどちらかを選ぶ 2 分枝。それぞれの節でも同じ還元 (次数 1、次数 > 残りの k、
// 辺の数 > 残りの k の 2 乗) を行う。枝の辺は、残っている頂点のうち次数が最大の頂点 (同じなら番号の小さいほう) と、
// その隣のうち次数が最大の頂点を結ぶ辺。
// 時間は、隣接の並べ替えに O(n + m log n)、根の還元に O(n k + m)、分枝に最悪 O(2^k k^3) (kernel の頂点は k^2 以下で、
// 1 節の還元は高々 k 回、そのつど残りの全頂点を走査するので O(k^3) 以下)。作業領域は O(n + m + k^2)。
// k の上限は置かず assert もしない。目安は k <= 20 で、k が 20 を超えても正しい答えを返すが、最悪 2^k の時間と
// k 段の再帰の深さになる。辺があるときは n - 1 頂点で覆えるので、k >= n - 1 ならすぐに返す。
namespace bounded_vertex_cover_internal {
// 還元のあとに残った kernel の探索。頂点は 0 から N - 1 の番号で、隣接は重複を落としたもの。状態は選んだ頂点の列
// cover で戻す (取り消しは最後に選んだ順に戻す)。
struct KernelSolver {
 int N, k, edges;
 std::vector<std::vector<int>> adj;
 std::vector<int> deg;
 std::vector<char> alive;
 std::vector<int> cover;
 KernelSolver(std::vector<std::vector<int>> a, int k_): N(int(a.size())), k(k_), adj(std::move(a)) {
  deg.resize(N);
  edges= 0;
  for(int v= 0; v < N; ++v) deg[v]= int(adj[v].size()), edges+= deg[v];
  edges/= 2;
  alive.assign(N, 1);
 }
 [[gnu::always_inline]] void take(int u) {
  cover.push_back(u);
  alive[u]= 0;
  edges-= deg[u];
  --k;
  for(int w: adj[u])
   if(alive[w]) --deg[w];
 }
 [[gnu::always_inline]] void undo() {
  const int u= cover.back();
  cover.pop_back();
  alive[u]= 1;
  ++k;
  for(int w: adj[u])
   if(alive[w]) ++deg[w];
  edges+= deg[u];
 }
 // 次数 1 と次数 > k の還元を、当たるものがなくなるまで行う。予算が尽きたら false を返す。
 bool reduce() {
  while(true) {
   int v1= -1;
   for(int v= 0; v < N; ++v)
    if(alive[v] && deg[v] == 1) {
     v1= v;
     break;
    }
   if(v1 != -1) {
    int u= -1;
    for(int w: adj[v1])
     if(alive[w]) {
      u= w;
      break;
     }
    take(u);
    if(k < 0) return false;
    continue;
   }
   int ud= -1;
   for(int v= 0; v < N; ++v)
    if(alive[v] && deg[v] > k) {
     ud= v;
     break;
    }
   if(ud != -1) {
    take(ud);
    if(k < 0) return false;
    continue;
   }
   break;
  }
  return true;
 }
 bool dfs() {
  const int saved= int(cover.size());
  auto fail= [&]() {
   while(int(cover.size()) > saved) undo();
   return false;
  };
  if(!reduce()) return fail();
  if(edges == 0) return true;
  if(edges > (long long)k * k) return fail();
  // 枝の辺: 次数が最大の頂点と、その隣のうち次数が最大の頂点。
  int a= -1, b= -1;
  for(int v= 0; v < N; ++v)
   if(alive[v] && deg[v] >= 1 && (a == -1 || deg[v] > deg[a] || (deg[v] == deg[a] && v < a))) a= v;
  for(int w: adj[a])
   if(alive[w] && (b == -1 || deg[w] > deg[b] || (deg[w] == deg[b] && w < b))) b= w;
  const int bd[]= {a, b};
  for(const int u: bd) {
   take(u);
   if(k >= 0 && dfs()) return true;
   while(int(cover.size()) > saved) undo();
  }
  return false;
 }
};
}  // namespace bounded_vertex_cover_internal
template <EdgeRange Es> inline std::optional<std::vector<int>> bounded_vertex_cover(int n, const Es& es, int k) {
 assert(n >= 0);
 // 辺の端を数える。ここで端点の範囲を確かめる。
 std::vector<int> start(n + 1, 0), len(n, 0);
 int m_lines= 0;
 for(auto [u, v]: es) {
  assert(0 <= u && u < n && 0 <= v && v < n);
  if(u == v) continue;
  ++len[u], ++len[v];
  ++m_lines;
 }
 if(k < 0) return std::nullopt;
 if(n == 0) return std::vector<int>{};
 if(m_lines == 0) return std::vector<int>{};
 if(k >= n - 1) {
  // 辺があれば、どの頂点か 1 つを除いた列 (n - 1 頂点) は頂点被覆になる。
  std::vector<int> all(n - 1);
  for(int i= 0; i < n - 1; ++i) all[i]= i;
  return all;
 }
 // 隣接を CSR で作る。自己ループを飛ばして数えた端の数で平らな列を確保し、頂点ごとに並べて重複を落とす。
 for(int v= 0; v < n; ++v) start[v + 1]= start[v] + len[v];
 std::vector<int> flat;
 flat.resize(std::size_t(start[n]));
 std::vector<int> cur(start.begin(), start.begin() + n);
 for(auto [u, v]: es) {
  if(u == v) continue;
  flat[cur[u]++]= v;
  flat[cur[v]++]= u;
 }
 std::vector<int>().swap(cur);
 int edges= 0;
 for(int v= 0; v < n; ++v) {
  const int s= start[v], e= s + len[v];
  std::sort(flat.begin() + s, flat.begin() + e);
  len[v]= int(std::unique(flat.begin() + s, flat.begin() + e) - (flat.begin() + s));
  edges+= len[v];
 }
 edges/= 2;
 if(edges == 0) return std::vector<int>{};
 // 根の還元 (次数 1 と次数 > k)。答えに入れる頂点は残る予算を減らすので、高々 k 個しか選ばれない。
 std::vector<int> deg(len);
 std::vector<char> alive(n, 1);
 std::vector<int> cover;
 cover.reserve(std::size_t(std::min(k, n)));
 std::vector<int> q;
 q.reserve(n);
 for(int v= 0; v < n; ++v)
  if(deg[v] == 1) q.push_back(v);
 auto take= [&](int u) {
  cover.push_back(u);
  alive[u]= 0;
  edges-= deg[u];
  --k;
  for(int i= start[u], e= i + len[u]; i < e; ++i) {
   const int w= flat[i];
   if(alive[w]) {
    --deg[w];
    if(deg[w] == 1) q.push_back(w);
   }
  }
 };
 while(true) {
  while(!q.empty()) {
   const int v= q.back();
   q.pop_back();
   if(!alive[v] || deg[v] != 1) continue;
   int u= -1;
   for(int i= start[v], e= i + len[v]; i < e; ++i)
    if(alive[flat[i]]) {
     u= flat[i];
     break;
    }
   take(u);
   if(k < 0) return std::nullopt;
  }
  int ud= -1;
  for(int v= 0; v < n; ++v)
   if(alive[v] && deg[v] > k) {
    ud= v;
    break;
   }
  if(ud == -1) break;
  take(ud);
  if(k < 0) return std::nullopt;
 }
 if(edges == 0) return cover;
 if(edges > (long long)k * k) return std::nullopt;
 // 残った頂点を kernel に縮める。残る頂点の次数は 2 以上 k 以下なので、その数は k^2 以下。
 std::vector<int> id(n, -1), orig;
 orig.reserve(std::size_t(edges));
 for(int v= 0; v < n; ++v)
  if(alive[v] && deg[v] > 0) id[v]= int(orig.size()), orig.push_back(v);
 const int N= int(orig.size());
 std::vector<std::vector<int>> cadj(N);
 for(int i= 0; i < N; ++i) {
  const int v= orig[i];
  for(int j= start[v], e= j + len[v]; j < e; ++j)
   if(alive[flat[j]]) cadj[i].push_back(id[flat[j]]);
 }
 bounded_vertex_cover_internal::KernelSolver solver(std::move(cadj), k);
 if(!solver.dfs()) return std::nullopt;
 for(const int u: solver.cover) cover.push_back(orig[u]);
 return cover;
}
