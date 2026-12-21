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
 int n= 0;                             // 袋の数 (頂点の数)
 std::vector<std::uint8_t> bag_size;    // 袋 u の大きさ (1 から 3)
 std::vector<int> parent;               // 袋 u の親 (-1 は根)
 std::vector<int> order;                // 根から幅優先で並べた袋。親は子より先にある
 std::vector<std::uint8_t> edge_mask;   // 袋 u の中の辺の印 (bit0 = (0,1)、bit1 = (0,2)、bit2 = (1,2))
 std::vector<std::uint8_t> to_parent;   // 袋 u の頂点 i が親の袋の何番目か + 1 (0 は無し) を 2 bit ずつ詰めたもの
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
  const int st= td.start[u], en= td.start[u + 1];
  assert(0 <= st && st <= en);
  const int k= en - st;
  assert(1 <= k && k <= 3);
  p.bag_size[u]= std::uint8_t(k);
  const int v0= td.vertex[st];
  assert(0 <= v0 && v0 < n);
  seen[v0]= 1;
  if(k >= 2) {
   const int v1= td.vertex[st + 1];
   assert(0 <= v1 && v1 < n);
   assert(v1 != v0);
   seen[v1]= 1;
   if(k == 3) {
    const int v2= td.vertex[st + 2];
    assert(0 <= v2 && v2 < n);
    assert(v2 != v0 && v2 != v1);
    seen[v2]= 1;
   }
  }
 }
 // 頂点の数が合わない分解 (頂点が抜けているか、n より大きい番号がある) を受けない。
 for(int v= 0; v < n; ++v) assert(seen[v]);
 assert(0 <= td.root && td.root < n);
 assert(int(td.tree_edge.size()) == n - 1);
 p.parent.assign(n, -2);
 bool ordered= true;
 for(const auto& e: td.tree_edge) {
  const auto& [a, b]= e;
  assert(0 <= a && a < n && 0 <= b && b < n);
  assert(b != td.root && p.parent[b] == -2);
  p.parent[b]= a;
  if(a >= b) ordered= false;
 }
 p.parent[td.root]= -1;
 if(ordered) {
  // 親の番号が子より小さいなら、番号の順がそのまま親の先に並ぶ順になる。
  p.order.resize(n);
  for(int u= 0; u < n; ++u) p.order[u]= u;
 } else {
  std::vector<int> first_child(n, -1), next_sibling(n, -1);
  for(const auto& e: td.tree_edge) {
   const int a= e[0], b= e[1];
   next_sibling[b]= first_child[a];
   first_child[a]= b;
  }
  p.order.reserve(n);
  p.order.push_back(td.root);
  for(std::size_t i= 0; i < p.order.size(); ++i) {
   const int u= p.order[i];
   for(int c= first_child[u]; c >= 0; c= next_sibling[c]) p.order.push_back(c);
  }
  assert(int(p.order.size()) == n);
 }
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
 // 短い隣接リストは線形に探すので並べなくてよい。
 for(int v= 0; v < n; ++v) {
  const int l= off[v], r= off[v + 1];
  if(r - l > 16) std::sort(adj.begin() + l, adj.begin() + r);
 }
 auto linked= [&](int x, int v, int lx, int rx, int lv, int rv) {
  if(rx - lx > rv - lv) {
   std::swap(x, v);
   std::swap(lx, lv);
   std::swap(rx, rv);
  }
  if(rx - lx <= 16) {
   for(int i= lx; i < rx; ++i)
    if(adj[i] == v) return true;
   return false;
  }
  return std::binary_search(adj.data() + lx, adj.data() + rx, v);
 };
 p.edge_mask.assign(n, 0);
 for(int u= 0; u < n; ++u) {
  const int st= td.start[u], k= p.bag_size[u];
  if(k == 1) continue;
  const int v0= td.vertex[st], v1= td.vertex[st + 1];
  const int l0= off[v0], r0= off[v0 + 1], l1= off[v1], r1= off[v1 + 1];
  std::uint8_t mask= 0;
  if(linked(v0, v1, l0, r0, l1, r1)) mask|= 1;
  if(k == 3) {
   const int v2= td.vertex[st + 2];
   const int l2= off[v2], r2= off[v2 + 1];
   if(linked(v0, v2, l0, r0, l2, r2)) mask|= 2;
   if(linked(v1, v2, l1, r1, l2, r2)) mask|= 4;
  }
  p.edge_mask[u]= mask;
 }
 p.to_parent.assign(n, 0);
 for(int u= 0; u < n; ++u) {
  const int par= p.parent[u];
  if(par < 0) continue;
  const int su= td.start[u], ku= p.bag_size[u];
  const int sp= td.start[par], kp= p.bag_size[par];
  const int pv0= td.vertex[sp];
  const int pv1= kp >= 2 ? td.vertex[sp + 1] : -1;
  const int pv2= kp >= 3 ? td.vertex[sp + 2] : -1;
  int code= 0;
  for(int i= 0; i < ku; ++i) {
   const int v= td.vertex[su + i];
   int q= 0;
   if(v == pv0) q= 1;
   else if(v == pv1) q= 2;
   else if(v == pv2) q= 3;
   code|= q << (2 * i);
  }
  p.to_parent[u]= std::uint8_t(code);
 }
 return p;
}
// 要素数が 72 以下のときはヒープを使わない int の並び (色の塗り分けの作業用)。
struct SmallInts {
 static constexpr int N= 72;
 int inl[N];
 std::vector<int> heap;
 int sz= 0;
 bool on_heap= false;
 int* data() { return on_heap ? heap.data() : inl; }
 const int* data() const { return on_heap ? heap.data() : inl; }
 void resize(int n) {
  sz= n;
  if(n <= N) on_heap= false;
  else {
   on_heap= true;
   if(int(heap.size()) < n) heap.resize(static_cast<std::size_t>(n));
  }
 }
 void assign(int n, int v) {
  resize(n);
  int* p= data();
  for(int i= 0; i < sz; ++i) p[i]= v;
 }
 int& operator[](int i) { return data()[i]; }
 int operator[](int i) const { return data()[i]; }
};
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
 // 袋の大きさと辺の印ごとの、独立集合として成り立つ状態 (小さい番号順)。使う型だけ作る。
 std::vector<int> valid[4][8];
 bool valid_built[4][8]= {};
 auto ensure_valid= [&](int k, int mask) {
  if(valid_built[k][mask]) return;
  valid_built[k][mask]= true;
  auto& v= valid[k][mask];
  const std::uint8_t bits= independent_valid_bits[mask];
  for(int s= 0; s < (1 << k); ++s)
   if((bits >> s) & 1) v.push_back(s);
 };
 // 袋ごとに成り立つ状態だけを詰めて dp を持つ。どの袋も成り立つ状態の値は 1 から始める。
 std::vector<std::size_t> voff(n + 1, 0);
 for(int u= 0; u < n; ++u) {
  ensure_valid(p.bag_size[u], p.edge_mask[u]);
  voff[u + 1]= voff[u] + valid[p.bag_size[u]][p.edge_mask[u]].size();
 }
 std::vector<Z> dp(voff[n], one);
 // 袋の木の辺の形 (袋の大きさと to_parent) と、子と親の袋の型ごとに、
 // 共通部分の状態の鍵で子の状態と親の状態をまとめる組を 1 回だけ作る。
 struct Projection {
  int ku, kp, pmask;
  int mp[3];
 };
 std::vector<Projection> projections;
 projections.reserve(16);
 int proj_id[576];
 for(int& x: proj_id) x= -1;
 // 袋の型の番号 (大きさ 1 は mask 0、大きさ 2 は 0 から 1、大きさ 3 は 0 から 7 の 11 通り)。
 auto type_id= [](int k, int mask) { return k == 1 ? 0 : (k == 2 ? 1 + mask : 3 + mask); };
 std::vector<int> plan_slot;
 plan_slot.reserve(16 * 121);
 struct Plan {
  int coff, poff, ng;
 };
 std::vector<Plan> plans;
 plans.reserve(16);
 std::vector<int> plan_coff, plan_cidx, plan_poff, plan_pidx;
 plan_coff.reserve(128), plan_cidx.reserve(128), plan_poff.reserve(128), plan_pidx.reserve(128);
 auto get_proj= [&](int ku, int kp, std::uint8_t tp) {
  const int code= ((ku - 1) * 3 + (kp - 1)) * 64 + tp;
  int id= proj_id[code];
  if(id >= 0) return id;
  id= int(projections.size());
  proj_id[code]= id;
  Projection pr{ku, kp, 0, {-1, -1, -1}};
  for(int j= 0; j < ku; ++j) {
   pr.mp[j]= ((tp >> (2 * j)) & 3) - 1;
   if(pr.mp[j] >= 0) pr.pmask|= 1 << pr.mp[j];
  }
  projections.push_back(pr);
  plan_slot.resize((id + 1) * 121, -1);
  return id;
 };
 auto get_plan= [&](int pid, int ku, int mu, int kp, int p_mask) {
  int& slot= plan_slot[pid * 121 + type_id(ku, mu) * 11 + type_id(kp, p_mask)];
  if(slot >= 0) return slot;
  const auto& pr= projections[pid];
  int key_group[8];
  for(int& x: key_group) x= -1;
  const auto& pvs= valid[kp][p_mask];
  const int vp= int(pvs.size());
  int pgroup[8];
  int ng= 0;
  for(int i= 0; i < vp; ++i) {
   int& g= key_group[pvs[i] & pr.pmask];
   if(g < 0) g= ng++;
   pgroup[i]= g;
  }
  const auto& cvs= valid[ku][mu];
  const int vc= int(cvs.size());
  int cgroup[8];
  for(int i= 0; i < vc; ++i) {
   int key= 0;
   for(int j= 0; j < pr.ku; ++j)
    if(pr.mp[j] >= 0 && ((cvs[i] >> j) & 1)) key|= 1 << pr.mp[j];
   cgroup[i]= key_group[key];
  }
  int coff[9]= {}, poff[9]= {}, cur[9], cbuf[8], pbuf[8];
  for(int i= 0; i < vc; ++i)
   if(cgroup[i] >= 0) ++coff[cgroup[i] + 1];
  for(int g= 0; g < ng; ++g) coff[g + 1]+= coff[g];
  for(int g= 0; g < ng; ++g) cur[g]= coff[g];
  for(int i= 0; i < vc; ++i)
   if(cgroup[i] >= 0) cbuf[cur[cgroup[i]]++]= i;
  for(int i= 0; i < vp; ++i) ++poff[pgroup[i] + 1];
  for(int g= 0; g < ng; ++g) poff[g + 1]+= poff[g];
  for(int g= 0; g < ng; ++g) cur[g]= poff[g];
  for(int i= 0; i < vp; ++i) pbuf[cur[pgroup[i]]++]= i;
  Plan pl;
  pl.ng= ng;
  pl.coff= int(plan_coff.size());
  const int cbase= int(plan_cidx.size());
  for(int g= 0; g <= ng; ++g) plan_coff.push_back(cbase + coff[g]);
  for(int i= 0; i < coff[ng]; ++i) plan_cidx.push_back(cbuf[i]);
  pl.poff= int(plan_poff.size());
  const int pbase= int(plan_pidx.size());
  for(int g= 0; g <= ng; ++g) plan_poff.push_back(pbase + poff[g]);
  for(int i= 0; i < poff[ng]; ++i) plan_pidx.push_back(pbuf[i]);
  slot= int(plans.size());
  plans.push_back(pl);
  return slot;
 };
 for(int idx= n - 1; idx >= 1; --idx) {
  const int u= p.order[idx], par= p.parent[u];
  const int ku= p.bag_size[u], kp= p.bag_size[par];
  const int pid= get_proj(ku, kp, p.to_parent[u]);
  const Plan& pl= plans[get_plan(pid, ku, p.edge_mask[u], kp, p.edge_mask[par])];
  const Z* du= dp.data() + voff[u];
  Z* dp_p= dp.data() + voff[par];
  for(int g= 0; g < pl.ng; ++g) {
   Z acc= zero;
   for(int i= plan_coff[pl.coff + g]; i < plan_coff[pl.coff + g + 1]; ++i) acc+= du[plan_cidx[i]];
   for(int i= plan_poff[pl.poff + g]; i < plan_poff[pl.poff + g + 1]; ++i) dp_p[plan_pidx[i]]*= acc;
  }
 }
 const int root= p.order[0];
 const Z* dr= dp.data() + voff[root];
 const int vr= int(voff[root + 1] - voff[root]);
 Z ans= zero;
 for(int s= 0; s < vr; ++s) ans+= dr[s];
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
 // 袋の大きさと辺の印ごとの、塗り分けとして成り立つ状態 (小さい番号順)。使う型だけ作る。
 std::vector<int> valid[4][8];
 bool valid_built[4][8]= {};
 auto ensure_valid= [&](int k, int mask) {
  if(valid_built[k][mask]) return;
  valid_built[k][mask]= true;
  auto& v= valid[k][mask];
  if(k == 1) {
   v.reserve(colors);
   for(int d0= 0; d0 < colors; ++d0) v.push_back(d0);
  } else if(k == 2) {
   v.reserve(powc[2]);
   for(int d1= 0; d1 < colors; ++d1)
    for(int d0= 0; d0 < colors; ++d0) {
     if((mask & 1) && d0 == d1) continue;
     v.push_back(d0 + d1 * colors);
    }
  } else {
   v.reserve(powc[3]);
   for(int d2= 0; d2 < colors; ++d2)
    for(int d1= 0; d1 < colors; ++d1)
     for(int d0= 0; d0 < colors; ++d0) {
      if(((mask & 1) && d0 == d1) || ((mask & 2) && d0 == d2) || ((mask & 4) && d1 == d2)) continue;
      v.push_back(d0 + d1 * colors + d2 * powc[2]);
     }
  }
 };
 // 袋ごとに成り立つ状態だけを詰めて dp を持つ。どの袋も成り立つ状態の値は 1 から始める。
 std::vector<std::size_t> voff(n + 1, 0);
 for(int u= 0; u < n; ++u) {
  ensure_valid(p.bag_size[u], p.edge_mask[u]);
  voff[u + 1]= voff[u] + valid[p.bag_size[u]][p.edge_mask[u]].size();
 }
 std::vector<Z> dp(voff[n], one);
 // 状態から各桁の色を取り出す表。鍵の表を作るときだけ使う。
 std::vector<std::array<int, 3>> digit;
 bool digit_ready= false;
 auto ensure_digit= [&]() {
  if(digit_ready) return;
  digit_ready= true;
  digit.resize(static_cast<std::size_t>(powc[3]));
  int i= 0;
  for(int d2= 0; d2 < colors; ++d2)
   for(int d1= 0; d1 < colors; ++d1)
    for(int d0= 0; d0 < colors; ++d0) digit[i++]= {d0, d1, d2};
 };
 // 袋の木の辺の形 (袋の大きさと to_parent) と、子と親の袋の型ごとに、
 // 共通部分の色の鍵で子の状態と親の状態をまとめる組を 1 回だけ作る。
 struct Projection {
  int ku, kp;
  int mp[3];
 };
 std::vector<Projection> projections;
 projections.reserve(16);
 int proj_id[576];
 for(int& x: proj_id) x= -1;
 // 袋の型の番号 (大きさ 1 は mask 0、大きさ 2 は 0 から 1、大きさ 3 は 0 から 7 の 11 通り)。
 auto type_id= [](int k, int mask) { return k == 1 ? 0 : (k == 2 ? 1 + mask : 3 + mask); };
 std::vector<int> plan_slot;
 plan_slot.reserve(16 * 121);
 struct Plan {
  int coff, poff, ng;
 };
 std::vector<Plan> plans;
 plans.reserve(16);
 std::vector<int> plan_coff, plan_cidx, plan_poff, plan_pidx;
 plan_coff.reserve(128), plan_cidx.reserve(128), plan_poff.reserve(128), plan_pidx.reserve(128);
 SmallInts key_group, pgroup, cgroup, coff, cidx, poff, pidx, cur;
 auto get_proj= [&](int ku, int kp, std::uint8_t tp) {
  const int code= ((ku - 1) * 3 + (kp - 1)) * 64 + tp;
  int id= proj_id[code];
  if(id >= 0) return id;
  id= int(projections.size());
  proj_id[code]= id;
  Projection pr{ku, kp, {-1, -1, -1}};
  for(int j= 0; j < ku; ++j) pr.mp[j]= ((tp >> (2 * j)) & 3) - 1;
  projections.push_back(pr);
  plan_slot.resize((id + 1) * 121, -1);
  return id;
 };
 auto get_plan= [&](int pid, int ku, int mu, int kp, int p_mask) {
  int& slot= plan_slot[pid * 121 + type_id(ku, mu) * 11 + type_id(kp, p_mask)];
  if(slot >= 0) return slot;
  ensure_digit();
  const int nkeys= powc[3];
  key_group.assign(nkeys, -1);
  const auto& pr= projections[pid];
  const auto& pvs= valid[kp][p_mask];
  const int vp= int(pvs.size());
  pgroup.resize(vp);
  int ng= 0;
  for(int i= 0; i < vp; ++i) {
   int key= 0;
   const auto& d= digit[pvs[i]];
   for(int j= 0; j < pr.ku; ++j) {
    const int q= pr.mp[j];
    if(q >= 0) key+= d[q] * powc[q];
   }
   int& g= key_group[key];
   if(g < 0) g= ng++;
   pgroup[i]= g;
  }
  const auto& cvs= valid[ku][mu];
  const int vc= int(cvs.size());
  cgroup.resize(vc);
  for(int i= 0; i < vc; ++i) {
   int key= 0;
   const auto& d= digit[cvs[i]];
   for(int j= 0; j < ku; ++j) {
    const int q= pr.mp[j];
    if(q >= 0) key+= d[j] * powc[q];
   }
   cgroup[i]= key_group[key];
  }
  coff.assign(ng + 1, 0);
  for(int i= 0; i < vc; ++i)
   if(cgroup[i] >= 0) ++coff[cgroup[i] + 1];
  for(int g= 0; g < ng; ++g) coff[g + 1]+= coff[g];
  cidx.resize(coff[ng]);
  cur.resize(ng);
  for(int g= 0; g < ng; ++g) cur[g]= coff[g];
  for(int i= 0; i < vc; ++i)
   if(cgroup[i] >= 0) cidx[cur[cgroup[i]]++]= i;
  poff.assign(ng + 1, 0);
  for(int i= 0; i < vp; ++i) ++poff[pgroup[i] + 1];
  for(int g= 0; g < ng; ++g) poff[g + 1]+= poff[g];
  pidx.resize(vp);
  for(int g= 0; g < ng; ++g) cur[g]= poff[g];
  for(int i= 0; i < vp; ++i) pidx[cur[pgroup[i]]++]= i;
  Plan pl;
  pl.ng= ng;
  pl.coff= int(plan_coff.size());
  const int cbase= int(plan_cidx.size());
  for(int g= 0; g <= ng; ++g) plan_coff.push_back(cbase + coff[g]);
  for(int i= 0; i < coff[ng]; ++i) plan_cidx.push_back(cidx[i]);
  pl.poff= int(plan_poff.size());
  const int pbase= int(plan_pidx.size());
  for(int g= 0; g <= ng; ++g) plan_poff.push_back(pbase + poff[g]);
  for(int i= 0; i < poff[ng]; ++i) plan_pidx.push_back(pidx[i]);
  slot= int(plans.size());
  plans.push_back(pl);
  return slot;
 };
 for(int idx= n - 1; idx >= 1; --idx) {
  const int u= p.order[idx], par= p.parent[u];
  const int ku= p.bag_size[u], kp= p.bag_size[par];
  const int pid= get_proj(ku, kp, p.to_parent[u]);
  const Plan& pl= plans[get_plan(pid, ku, p.edge_mask[u], kp, p.edge_mask[par])];
  const Z* du= dp.data() + voff[u];
  Z* dp_p= dp.data() + voff[par];
  for(int g= 0; g < pl.ng; ++g) {
   Z acc= zero;
   for(int i= plan_coff[pl.coff + g]; i < plan_coff[pl.coff + g + 1]; ++i) acc+= du[plan_cidx[i]];
   for(int i= plan_poff[pl.poff + g]; i < plan_poff[pl.poff + g + 1]; ++i) dp_p[plan_pidx[i]]*= acc;
  }
 }
 const int root= p.order[0];
 const Z* dr= dp.data() + voff[root];
 const int vr= int(voff[root + 1] - voff[root]);
 Z ans= zero;
 for(int s= 0; s < vr; ++s) ans+= dr[s];
 return ans;
}
