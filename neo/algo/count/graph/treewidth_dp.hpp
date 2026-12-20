#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "neo/algo/decide/graph/tree_decomposition_width2.hpp"
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
// 幅 2 以下の木分解 (袋の大きさが 3 以下) の上で、独立集合の数と c 色の塗り分けの数を法 Z で返す。
//   count_independent_sets_width2(td, es): 空集合を含む独立集合の数。
//   count_colorings_width2(td, es, colors): 隣り合う 2 頂点が同じ色にならない colors 色の塗り分けの数 (色の名前は区別する)。
// 頂点の数 n は td.start.size() - 1 から取る (袋の数も n)。
// 袋の大きさが 3 を超える分解と、頂点の並びが 0 から n - 1 をちょうど覆わない分解、木になっていない分解は assert で止める。
// colors が 1 未満なら assert で止める。
// n = 0 のときは独立集合 1、塗り分け 1 を返す。
// 自己ループは無視し、多重辺は 1 本として扱う。
// 辺の列 es は EdgeRange (構造化束縛で 2 つの端点に分けられる並び) なら何でもよい。
// TreeDecompositionWidth2 は辺を持たないので、es を別に受ける。
// 分解だけではグラフが決まらないため (同じ分解を返す K_{2,3} と K_{2,3} に辺を 1 本足したグラフがある)、es なしでは数えられない。
// 前提は、td が木分解の 2 つの性質 (すべての辺がどこかの袋に入る、頂点を含む袋が袋の木の上で連結) を満たすこと。
// 袋の中の辺だけを見て制約を課すので、この前提が破れていれば辺が覆われない分だけ多く数える。
namespace treewidth_dp_internal {
// 袋の中の辺の印 (bit0 = (0,1)、bit1 = (0,2)、bit2 = (1,2)) から、独立集合として成り立つ状態の集合を bit で返す。
constexpr std::uint8_t make_independent_valid(int edge_mask) {
 std::uint8_t r= 0;
 for(int s= 0; s < 8; ++s) {
  bool ok= true;
  if((edge_mask & 1) && (s & 3) == 3) ok= false;
  if((edge_mask & 2) && (s & 5) == 5) ok= false;
  if((edge_mask & 4) && (s & 6) == 6) ok= false;
  if(ok) r|= std::uint8_t(1u << s);
 }
 return r;
}
inline constexpr std::uint8_t independent_valid_bits[8]= {
 make_independent_valid(0), make_independent_valid(1), make_independent_valid(2), make_independent_valid(3),
 make_independent_valid(4), make_independent_valid(5), make_independent_valid(6), make_independent_valid(7),
};
// 分解と辺から、DP に共通の下ごしらえをまとめたもの。
struct Prepared {
 int n= 0;                                  // 袋の数 (頂点の数)
 std::vector<int> bag_size;                 // 袋 u の大きさ (1 から 3)
 std::vector<int> parent;                   // 袋 u の親 (-1 は根)
 std::vector<int> order;                    // 根から幅優先で並べた袋。親は子より先にある
 std::vector<std::uint8_t> edge_mask;       // 袋 u の中の辺の印 (bit0 = (0,1)、bit1 = (0,2)、bit2 = (1,2))
 std::vector<std::array<int, 3>> to_parent; // 袋 u の頂点 i が親の袋の何番目か。無ければ -1
};
// td の形を確かめ、袋の木の親子と袋の中の辺を求める。
template <EdgeRange Es> Prepared make_prepared(const TreeDecompositionWidth2& td, const Es& es) {
 Prepared p;
 assert(!td.start.empty());
 const int n= int(td.start.size()) - 1;
 p.n= n;
 assert(td.start.front() == 0);
 assert(td.start.back() == int(td.vertex.size()));
 if(n == 0) {
  assert(td.tree_edge.empty());
  return p;
 }
 std::vector<char> seen(n, 0);
 p.bag_size.resize(n);
 for(int u= 0; u < n; ++u) {
  assert(0 <= td.start[u] && td.start[u] <= td.start[u + 1]);
  const int k= td.start[u + 1] - td.start[u];
  assert(1 <= k && k <= 3);
  p.bag_size[u]= k;
  for(int i= td.start[u]; i < td.start[u + 1]; ++i) {
   const int v= td.vertex[i];
   assert(0 <= v && v < n);
   seen[v]= 1;
   for(int j= td.start[u]; j < i; ++j) assert(td.vertex[j] != v);
  }
 }
 // 頂点の数が合わない分解 (頂点が抜けているか、n より大きい番号がある) を受けない。
 for(int v= 0; v < n; ++v) assert(seen[v]);
 assert(0 <= td.root && td.root < n);
 assert(int(td.tree_edge.size()) == n - 1);
 p.parent.assign(n, -2);
 std::vector<int> child_count(n, 0);
 for(const auto& e: td.tree_edge) {
  const auto& [a, b]= e;
  assert(0 <= a && a < n && 0 <= b && b < n);
  assert(b != td.root && p.parent[b] == -2);
  p.parent[b]= a;
  ++child_count[a];
 }
 p.parent[td.root]= -1;
 std::vector<int> child_start(n + 1, 0);
 for(int u= 0; u < n; ++u) child_start[u + 1]= child_start[u] + child_count[u];
 std::vector<int> child_list(child_start[n]);
 {
  std::vector<int> cur(child_start.begin(), child_start.end() - 1);
  for(const auto& e: td.tree_edge) child_list[cur[e[0]]++]= e[1];
 }
 p.order.reserve(n);
 p.order.push_back(td.root);
 for(std::size_t i= 0; i < p.order.size(); ++i) {
  const int u= p.order[i];
  for(int j= child_start[u]; j < child_start[u + 1]; ++j) p.order.push_back(child_list[j]);
 }
 assert(int(p.order.size()) == n);
 // 辺の有無を引くための隣接の CSR。
 std::vector<int> off(n + 1, 0);
 for(const auto& e: es) {
  const auto& [a0, b0]= e;
  assert(0 <= a0 && a0 < n && 0 <= b0 && b0 < n);
  if(a0 == b0) continue;
  ++off[a0 + 1], ++off[b0 + 1];
 }
 for(int v= 0; v < n; ++v) off[v + 1]+= off[v];
 std::vector<int> adj(off[n]);
 {
  std::vector<int> cur(off.begin(), off.end() - 1);
  for(const auto& e: es) {
   const auto& [a0, b0]= e;
   if(a0 == b0) continue;
   adj[cur[a0]++]= b0, adj[cur[b0]++]= a0;
  }
 }
 for(int v= 0; v < n; ++v) {
  const int l= off[v], r= off[v + 1];
  if(r - l > 1) std::sort(adj.begin() + l, adj.begin() + r);
 }
 auto adjacent= [&](int a, int b) {
  if(off[a + 1] - off[a] > off[b + 1] - off[b]) std::swap(a, b);
  return std::binary_search(adj.data() + off[a], adj.data() + off[a + 1], b);
 };
 p.edge_mask.assign(n, 0);
 for(int u= 0; u < n; ++u) {
  const int st= td.start[u], k= p.bag_size[u];
  std::uint8_t mask= 0;
  if(k >= 2) {
   const int v0= td.vertex[st], v1= td.vertex[st + 1];
   if(adjacent(v0, v1)) mask|= 1;
   if(k == 3) {
    const int v2= td.vertex[st + 2];
    if(adjacent(v0, v2)) mask|= 2;
    if(adjacent(v1, v2)) mask|= 4;
   }
  }
  p.edge_mask[u]= mask;
 }
 p.to_parent.assign(n, {-1, -1, -1});
 for(int u= 0; u < n; ++u) {
  const int par= p.parent[u];
  if(par < 0) continue;
  const int su= td.start[u], ku= p.bag_size[u];
  const int sp= td.start[par], kp= p.bag_size[par];
  for(int i= 0; i < ku; ++i) {
   const int v= td.vertex[su + i];
   for(int j= 0; j < kp; ++j)
    if(td.vertex[sp + j] == v) p.to_parent[u][i]= j;
  }
 }
 return p;
}
}  // namespace treewidth_dp_internal
// 幅 2 以下の木分解 td の上で、グラフ (辺の列 es) の空集合を含む独立集合の数を数える。
// 袋 u の状態は袋の頂点ごとの入る / 入らない (2^{|袋|} 通り) で、袋の中で辺で結ばれた 2 頂点が両方入る状態は 0 にする。
// 袋の木を根から幅優先でたどり、逆の順に子の袋から親の袋へ寄与を掛け合わせる。
// 子の袋と親の袋の共通部分の状態が一致するものだけを足し、子の袋にだけある頂点の寄与を込める。
// 時間は O(n 2^3)、作業領域は O(n 2^3)。
template <class Z= ZMod<998244353>, EdgeRange Es> Z count_independent_sets_width2(const TreeDecompositionWidth2& td, const Es& es) {
 using namespace treewidth_dp_internal;
 const Prepared p= make_prepared(td, es);
 const int n= p.n;
 if(n == 0) return Z(1);
 const Z one= Z(1), zero= Z(0);
 std::vector<std::array<Z, 8>> dp(n);
 for(int u= 0; u < n; ++u) {
  const int states= 1 << p.bag_size[u];
  const std::uint8_t bits= independent_valid_bits[p.edge_mask[u]];
  for(int s= 0; s < states; ++s) dp[u][s]= ((bits >> s) & 1) ? one : zero;
 }
 for(int idx= n - 1; idx >= 1; --idx) {
  const int u= p.order[idx], par= p.parent[u];
  const int ku= p.bag_size[u], kp= p.bag_size[par];
  const auto& mp= p.to_parent[u];
  int pmask= 0;
  for(int i= 0; i < ku; ++i)
   if(mp[i] >= 0) pmask|= 1 << mp[i];
  Z sums[8]= {};
  for(int t= 0; t < (1 << ku); ++t) {
   int key= 0;
   for(int i= 0; i < ku; ++i)
    if(mp[i] >= 0 && ((t >> i) & 1)) key|= 1 << mp[i];
   sums[key]+= dp[u][t];
  }
  for(int s= 0; s < (1 << kp); ++s) dp[par][s]*= sums[s & pmask];
 }
 const int root= p.order[0];
 Z ans= zero;
 for(int s= 0; s < (1 << p.bag_size[root]); ++s) ans+= dp[root][s];
 return ans;
}
// 幅 2 以下の木分解 td の上で、グラフ (辺の列 es) の colors 色の塗り分けの数を数える。
// 色の名前は区別し、隣り合う 2 頂点が同じ色になる塗り分けは数えない。
// 袋 u の状態は袋の頂点への色の割り当て (colors^{|袋|} 通り) で、袋の中で辺で結ばれた 2 頂点が同じ色の状態は 0 にする。
// 子の袋と親の袋の共通部分の色が一致するものだけを足し、子の袋にだけある頂点の寄与を込める。
// 時間は O(n colors^3)、作業領域は O(n colors^3)。
template <class Z= ZMod<998244353>, EdgeRange Es> Z count_colorings_width2(const TreeDecompositionWidth2& td, const Es& es, int colors) {
 assert(colors >= 1);
 using namespace treewidth_dp_internal;
 const Prepared p= make_prepared(td, es);
 const int n= p.n;
 if(n == 0) return Z(1);
 const Z one= Z(1), zero= Z(0);
 int powc[4];
 powc[0]= 1;
 for(int i= 1; i < 4; ++i) powc[i]= powc[i - 1] * colors;
 const int max_states= powc[3];
 std::vector<std::array<int, 3>> digit(static_cast<std::size_t>(max_states));
 for(int s= 0; s < max_states; ++s) {
  int x= s;
  for(int i= 0; i < 3; ++i) digit[s][i]= x % colors, x/= colors;
 }
 std::vector<int> valid[4][8];
 for(int k= 1; k <= 3; ++k) {
  const int states= powc[k];
  for(int mask= 0; mask < 8; ++mask) {
   auto& v= valid[k][mask];
   for(int s= 0; s < states; ++s) {
    const auto& d= digit[s];
    bool ok= true;
    if(k >= 2 && (mask & 1) && d[0] == d[1]) ok= false;
    if(k == 3 && (mask & 2) && d[0] == d[2]) ok= false;
    if(k == 3 && (mask & 4) && d[1] == d[2]) ok= false;
    if(ok) v.push_back(s);
   }
  }
 }
 std::vector<std::size_t> off(n);
 std::size_t total= 0;
 for(int u= 0; u < n; ++u) {
  off[u]= total;
  total+= std::size_t(powc[p.bag_size[u]]);
 }
 std::vector<Z> dp(total, zero);
 for(int u= 0; u < n; ++u) {
  Z* d= dp.data() + off[u];
  for(int s: valid[p.bag_size[u]][p.edge_mask[u]]) d[s]= one;
 }
 std::vector<Z> sums(static_cast<std::size_t>(max_states));
 for(int idx= n - 1; idx >= 1; --idx) {
  const int u= p.order[idx], par= p.parent[u];
  const int ku= p.bag_size[u], kp= p.bag_size[par];
  const int su= powc[ku], sp= powc[kp];
  const auto& mp= p.to_parent[u];
  int shared_pos[3], sh= 0;
  for(int i= 0; i < ku; ++i)
   if(mp[i] >= 0) shared_pos[sh++]= mp[i];
  for(int s= 0; s < sp; ++s) sums[s]= zero;
  const Z* du= dp.data() + off[u];
  for(int t= 0; t < su; ++t) {
   int key= 0;
   for(int i= 0; i < ku; ++i) {
    const int j= mp[i];
    if(j >= 0) key+= digit[t][i] * powc[j];
   }
   sums[key]+= du[t];
  }
  Z* dp_p= dp.data() + off[par];
  for(int s= 0; s < sp; ++s) {
   int key= 0;
   for(int x= 0; x < sh; ++x) {
    const int j= shared_pos[x];
    key+= digit[s][j] * powc[j];
   }
   dp_p[s]*= sums[key];
  }
 }
 const int root= p.order[0];
 const Z* dr= dp.data() + off[root];
 Z ans= zero;
 for(int s= 0; s < powc[p.bag_size[root]]; ++s) ans+= dr[s];
 return ans;
}
