#pragma once
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <ranges>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/graph/adjacency.hpp"
#include "neo/base/ds/tree/CentroidDecomposition.hpp"
// 木の頂点の組 {u, v} (u != v) を距離ごとに数える。返り値は大きさ n で、d 番目が距離 d の組の数 (0 番目は 0)。
// 畳み込みの核は、使う側が include する (neo/base/core/convolve/ntt.hpp など)。
//
// 重心分解する。重心 c では、c の隣から伸びる部分木ごとに深さの個数の列 h を作り、短い順に acc (c と、前の部分木の列の和) との積を足してから acc に h を足す。
// こうすると、c を通る組がちょうど 1 回ずつ数えられ、畳み込みは部分木ごとに 1 回で済む。
// 積は、短い方が 64 項以下なら素朴に足す。ほかは変換で求め、係数の上限が 998244353 より小さければ 1 つの法で、そうでなければ 2 つの法で求めて復元する。
// 全体で O(n log^2 n)。
namespace tree_distance_frequency_internal {
using u32= std::uint32_t;
using u64= unsigned long long;
inline constexpr u32 P1= 998244353, P2= 897581057;
// ans[i + j] に a[i] b[j] を足す。n <= m。a と b は深さごとの頂点の数。sa、ma は a の和と最大値。
struct Product {
 std::vector<u32> r1, r2;
 long long* ans;
 template <u32 P> void transform(const u32* a, int n, const u32* b, int m, std::vector<u32>& out) {
  using Z= ZMod<P>;
  static_assert(sizeof(Z) == sizeof(u32));
  out.resize(n + m - 1);
  // 個数は法より小さいので、そのまま値になる。
  convolve_range(reinterpret_cast<const Z*>(a), n, reinterpret_cast<const Z*>(b), m, 0, n + m - 1, reinterpret_cast<Z*>(out.data()));
  for(u32& x: out) x= reinterpret_cast<const Z&>(x).val();
 }
 void operator()(const u32* a, int n, const u32* b, int m, u64 sa, u64 ma) {
  if(n <= 64) {
   for(int i= 0; i < n; ++i)
    if(const u64 x= a[i])
     for(int j= 0; j < m; ++j) ans[i + j]+= (long long)(x * b[j]);
   return;
  }
  u64 sb= 0, mb= 0;
  for(int j= 0; j < m; ++j) sb+= b[j], mb= std::max<u64>(mb, b[j]);
  const int len= n + m - 1;
  transform<P1>(a, n, b, m, r1);
  if(std::min(sa * mb, sb * ma) < P1) {
   for(int k= 0; k < len; ++k) ans[k]+= r1[k];
   return;
  }
  transform<P2>(a, n, b, m, r2);
  constexpr u64 INV= ZMod<P2>(P1).inv().val();  // P1^{-1} mod P2
  for(int k= 0; k < len; ++k) ans[k]+= r1[k] + u64(P1) * ((r2[k] + u64(P2) - r1[k] % P2) * INV % P2);
 }
};
}
template <EdgeRange Es> std::vector<long long> tree_distance_frequency(int n, const Es& es) {
 using namespace tree_distance_frequency_internal;
 std::vector<long long> ans(n, 0);
 if(n < 2) return ans;
 assert(int(std::ranges::size(es)) == n - 1);
 // 頂点を幅優先の順に番号し直す。子の番号が続くので、重心分解の走査がメモリの上で近くなる。
 CSR<int> adj;
 {
  const CSR<int> g= adjacency_vertex(n, es, Dir::both);
  std::vector<int> order{0}, par{-1}, id(n, -1);
  order.reserve(n), par.reserve(n), id[0]= 0;
  for(int i= 0; i < int(order.size()); ++i)
   for(int v: g[order[i]])
    if(id[v] < 0) id[v]= int(order.size()), order.push_back(v), par.push_back(i);
  assert(int(order.size()) == n);
  adj.start.assign(n + 1, 0), adj.dat.resize(2 * (n - 1));
  for(int i= 1; i < n; ++i) ++adj.start[i + 1], ++adj.start[par[i] + 1];
  for(int i= 0; i < n; ++i) adj.start[i + 1]+= adj.start[i];
  std::vector<int> at(adj.start.begin(), adj.start.end() - 1);
  for(int i= 1; i < n; ++i) adj.dat[at[i]++]= par[i], adj.dat[at[par[i]]++]= i;
 }
 CentroidDecomposition cd(n, adj);
 Product product{{}, {}, ans.data()};
 std::vector<int> child(n), len, off, head, sorted;
 std::vector<u32> num, acc;
 cd.run([&](int, int) {
  const std::vector<int>& comp= cd.comp2;  // c から近い順
  const int total= int(comp.size());
  if(total < 2) return;
  const int* depth= cd.distc.data();
  const int* first= cd.first.data();
  int k= 0;  // 子の部分木の数
  for(int i= 1; i < total && depth[comp[i]] == 1; ++i) child[comp[i]]= k++;
  len.assign(k, 0);
  for(int i= 1; i < total; ++i) {
   const int u= comp[i];
   len[child[first[u]]]= depth[u] + 1;  // 深さの順に見るので、最後が最大
  }
  off.assign(k + 1, 0);
  for(int j= 0; j < k; ++j) off[j + 1]= off[j] + len[j];
  num.assign(off[k], 0);
  for(int i= 1; i < total; ++i) {
   const int u= comp[i];
   ++num[off[child[first[u]]] + depth[u]];
  }
  // 部分木を列の短い順に並べる。
  head.assign(cd.maxdc + 3, 0), sorted.resize(k);
  for(int j= 0; j < k; ++j) ++head[len[j] + 1];
  for(std::size_t i= 1; i < head.size(); ++i) head[i]+= head[i - 1];
  for(int j= 0; j < k; ++j) sorted[head[len[j]]++]= j;
  acc.assign(1, 1);
  u64 sum= 1, top= 1;
  for(int j: sorted) {
   const u32* h= num.data() + off[j];
   const int m= len[j], a= int(acc.size());
   product(acc.data(), a, h, m, sum, top);
   if(m > a) acc.resize(m, 0);
   for(int d= 1; d < m; ++d) acc[d]+= h[d], sum+= h[d], top= std::max<u64>(top, acc[d]);
  }
 });
 return ans;
}
