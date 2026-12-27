#pragma once
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <ranges>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/graph/adjacency.hpp"
// 木の頂点の組 {u, v} (u != v) を距離ごとに数える。返り値は大きさ n で、d 番目が距離 d の組の数 (0 番目は 0)。
// 畳み込みの核は、使う側が include する (neo/base/core/convolve/ntt.hpp など)。
//
// 0 を根にして、高さ (部分木の一番深い頂点までの段数) が最大の子をつないだ鎖 (長鎖) に分ける。
//   祖先と子孫の組は、深さが d 以上の頂点の数がそのまま距離 d の数になる。
//   ほかの組は、最も浅い共通の祖先が乗る鎖ごとに数える。鎖の i 番目の頂点から下がる鎖でない子の部分木の、深さの個数の列を B_i とする。
//     同じ i の中の組は、子を低い順にまとめて畳み込む。
//     違う i < j の組は、鎖の位置で分割統治し、左の半分の B_i と、右の半分の鎖の頂点と B_j を畳み込む。
// B_i の高さの和は n 以下なので、全体で O(n log^2 n)。直線に近い木では畳み込みが要らず、高さの低い木では小さい畳み込みだけになる。
// 積は、短い方の 0 でない項が 64 個以下なら素朴に足す。ほかは変換で求め、係数の上限が 998244353 より小さければ 1 つの法で、そうでなければ 2 つの法で求めて復元する。
namespace tree_distance_frequency_internal {
using u32= std::uint32_t;
using u64= unsigned long long;
inline constexpr u32 P1= 998244353, P2= 897581057;
struct Product {
 std::vector<u32> r1, r2;
 template <u32 P> void transform(const u32* a, int n, const u32* b, int m, std::vector<u32>& out) {
  using Z= ZMod<P>;
  static_assert(sizeof(Z) == sizeof(u32));
  out.resize(n + m - 1);
  // 個数は法より小さいので、そのまま値になる。
  convolve_range(reinterpret_cast<const Z*>(a), n, reinterpret_cast<const Z*>(b), m, 0, n + m - 1, reinterpret_cast<Z*>(out.data()));
  for(u32& x: out) x= reinterpret_cast<const Z&>(x).val();
 }
 // ans[i + j] に a[i] b[j] を足す。a と b は深さごとの頂点の数。
 void operator()(const u32* a, int n, const u32* b, int m, long long* ans) {
  if(n > m) std::swap(a, b), std::swap(n, m);
  if(n <= 64 || std::count_if(a, a + n, [](u32 x) { return x != 0; }) <= 64) {
   for(int i= 0; i < n; ++i)
    if(const u64 x= a[i])
     for(int j= 0; j < m; ++j) ans[i + j]+= (long long)(x * b[j]);
   return;
  }
  u64 sa= 0, ma= 0, sb= 0, mb= 0;
  for(int i= 0; i < n; ++i) sa+= a[i], ma= std::max<u64>(ma, a[i]);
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
// 長さ len の鎖で、位置 i の B_i (深さ 1 以上の個数。大きさ sz[i]、無ければ 0) の組を分割統治で数える。
struct Path {
 const u32* lb;    // B_i を並べた配列
 const int* off;   // B_i の始まり
 const int* sz;    // B_i の大きさ (最も深い頂点の深さ + 1)
 const int* cnt;   // cnt[i] は、位置 i より手前で B が空でない位置の数
 long long* ans;
 Product& product;
 std::vector<u32> f, g;
 void solve(int lo, int hi) {
  if(hi - lo <= 1 || cnt[hi] == cnt[lo]) return;
  const int mid= (lo + hi) / 2;
  solve(lo, mid), solve(mid, hi);
  if(cnt[mid] == cnt[lo]) return;
  // 左の B_i は鎖の位置 mid からの距離に、右の鎖の頂点と B_j も mid からの距離に直す。左の列は先頭の 0 を省く (添字は距離 - low)。
  int low= hi, high= 0, ng= hi - mid;
  for(int i= lo; i < mid; ++i)
   if(sz[i]) low= std::min(low, mid - i + 1), high= std::max(high, mid - i + sz[i]);
  for(int j= mid; j < hi; ++j)
   if(sz[j]) ng= std::max(ng, j - mid + sz[j]);
  f.assign(high - low, 0), g.assign(ng, 0);
  for(int i= lo; i < mid; ++i)
   for(int a= 1; a < sz[i]; ++a) f[mid - i + a - low]+= lb[off[i] + a];
  for(int j= mid; j < hi; ++j) {
   ++g[j - mid];
   for(int b= 1; b < sz[j]; ++b) g[j - mid + b]+= lb[off[j] + b];
  }
  product(f.data(), high - low, g.data(), ng, ans + low);
 }
};
}
template <EdgeRange Es> std::vector<long long> tree_distance_frequency(int n, const Es& es) {
 using namespace tree_distance_frequency_internal;
 using tree_distance_frequency_internal::u32;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
 std::vector<long long> ans(n, 0);
 if(n < 2) return ans;
 assert(int(std::ranges::size(es)) == n - 1);
 // 頂点を幅優先の順に番号し直す。子の番号は cs[i] から ce[i] の手前まで続く。
 std::vector<int> cs(n), ce(n), height(n, 1), longest(n, -1);
 {
  const CSR<int> g= adjacency_vertex(n, es, Dir::both);
  std::vector<int> order{0}, id(n, -1);
  order.reserve(n), id[0]= 0;
  for(int i= 0; i < int(order.size()); ++i) {
   cs[i]= int(order.size());
   for(int v: g[order[i]])
    if(id[v] < 0) id[v]= int(order.size()), order.push_back(v);
   ce[i]= int(order.size());
  }
  assert(int(order.size()) == n);
 }
 for(int i= n - 1; i >= 0; --i)
  for(int c= cs[i]; c < ce[i]; ++c)
   if(height[i] <= height[c]) height[i]= height[c] + 1, longest[i]= c;
 // 祖先と子孫の組
 {
  std::vector<int> depth(n, 0);
  for(int i= 0; i < n; ++i)
   for(int c= cs[i]; c < ce[i]; ++c) depth[c]= depth[i] + 1;
  std::vector<int> num(n, 0);
  for(int i= 0; i < n; ++i) ++num[depth[i]];
  long long s= 0;
  for(int d= n - 1; d > 0; --d) ans[d]+= s+= num[d];
 }
 // 鎖の先頭を、番号の大きい順 (子が先) に処理する。先頭 t の部分木の深さの列は prof の start[t] から height[t] 個。
 std::vector<u32> prof(n), lb, acc;
 std::vector<int> start(n), path, off, sz, cnt, light, sorted, head;
 std::vector<char> top(n, 1);
 for(int i= 0; i < n; ++i)
  if(longest[i] >= 0) top[longest[i]]= 0;
 Product product;
 int used= 0;
 for(int t= n - 1; t >= 0; --t) {
  if(!top[t]) continue;
  const int len= height[t];
  path.assign(1, t);
  while(longest[path.back()] >= 0) path.push_back(longest[path.back()]);
  start[t]= used, used+= len;
  u32* p= prof.data() + start[t];
  std::fill(p, p + len, 1);
  lb.clear(), off.assign(len, 0), sz.assign(len, 0), cnt.assign(len + 1, 0);
  for(int i= 0; i < len; ++i) {
   const int u= path[i];
   light.clear();
   for(int c= cs[u]; c < ce[u]; ++c)
    if(c != longest[u]) light.push_back(c);
   cnt[i + 1]= cnt[i] + !light.empty();
   if(light.empty()) continue;
   // 低い順に、数え上げで並べる。
   int high= 0;
   for(int c: light) high= std::max(high, height[c]);
   head.assign(high + 2, 0), sorted.resize(light.size());
   for(int c: light) ++head[height[c] + 1];
   for(int h= 1; h <= high; ++h) head[h + 1]+= head[h];
   for(int c: light) sorted[head[height[c]]++]= c;
   acc.assign(high + 1, 0);
   int have= 0;  // acc の使っている大きさ
   for(int c: sorted) {
    const u32* h= prof.data() + start[c];
    if(have) product(acc.data(), have, h, height[c], ans.data() + 1);
    for(int d= 0; d < height[c]; ++d) acc[d + 1]+= h[d];
    have= height[c] + 1;
   }
   off[i]= int(lb.size()), sz[i]= have;
   lb.insert(lb.end(), acc.begin(), acc.end());
   for(int a= 1; a < have; ++a) p[i + a]+= acc[a];
  }
  if(cnt[len]) {
   Path solver{lb.data(), off.data(), sz.data(), cnt.data(), ans.data(), product, {}, {}};
   solver.solve(0, len);
  }
 }
 return ans;
}
