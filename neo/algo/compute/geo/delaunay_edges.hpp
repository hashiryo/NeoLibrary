#pragma once
#include <algorithm>
#include <bit>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/geo/Point.hpp"
#include "neo/base/core/util/radix_sort.hpp"
// ドロネー三角形分割 (Guibas–Stolfi の分割統治を、切る向きを x と y で交互にした Dwyer の形)。点の半分ずつを
// 別々に分割して、共通接線で繋ぐ。細長い三角形を作って消す回数が、x だけで切るより少ない。
// 辺は quad-edge 構造で両方向に持ち (e と e ^ 1 が逆向き)、辺を消すときは両方向を消して番号を使い回す。
// 座標が整数なら、外接円の内側かの判定は行列式で exact (64 bit の座標は wide_t<K>、32 bit 以下の座標は __int128)。同じ座標の点は 1 つにまとめ、
// 元の添字との辺 (長さ 0) も返す。返すのは三角形分割の辺 (点の添字の組)。
namespace delaunay_internal {
template <class K> struct Builder {
 using P= Point<K>;
 // 行列式は座標の 4 次なので、int 以下の座標では 1 段広い型 (long long) に収まらない。__int128 で計算する。
 using W= std::conditional_t<std::is_integral_v<K> && (sizeof(K) <= 4), __int128, wide_t<K>>;
 struct Edge {
  int to, ccw, cw;  // to < 0 なら消した辺
 };
 std::vector<int> open_address;  // 消した辺の組の、偶数のほうの番号
 std::vector<P> pos;             // 重複を除いた点 (分割する順)
 std::vector<Edge> edges;
 std::vector<std::pair<int, int>> dup;  // 同じ座標の点と、まとめた先の点
 // axis = 0 なら (x, y)、axis = 1 なら (y, -x) の辞書順で p が q より前か。後者は前者を 90 度回した順。
 static bool before(const P& p, const P& q, int axis) {
  if(axis) return p.y != q.y ? p.y < q.y : p.x > q.x;
  return p.x != q.x ? p.x < q.x : p.y < q.y;
 }
 // d から見て a, b, c の外接円の内側に d があるか。a, b, c は反時計回り。
 static bool inside_circumcircle(P a, P b, P c, P d) {
  a= a - d, b= b - d, c= c - d;
  W val= cross(b, c) * W(norm2(a)) + cross(c, a) * W(norm2(b)) + cross(a, b) * W(norm2(c));
  return val > 0;
 }
 std::pair<int, int> new_edge(int u, int v) {
  int e;
  if(open_address.empty()) e= (int)edges.size(), edges.resize(e + 2);
  else e= open_address.back(), open_address.pop_back();
  edges[e]= {v, e, e}, edges[e ^ 1]= {u, e ^ 1, e ^ 1};
  return {e, e ^ 1};
 }
 void erase_single_edge(int e) {
  int eccw= edges[e].ccw, ecw= edges[e].cw;
  edges[eccw].cw= ecw;
  edges[ecw].ccw= eccw;
  edges[e].to= -1;
 }
 void erase_edge_pair(int e) {
  erase_single_edge(e), erase_single_edge(e ^ 1);
  open_address.push_back(e & ~1);
 }
 void insert_ccw_after(int e, int x) {
  int xccw= edges[x].ccw;
  edges[e].ccw= xccw;
  edges[xccw].cw= e;
  edges[e].cw= x;
  edges[x].ccw= e;
 }
 void insert_cw_after(int e, int x) {
  int xcw= edges[x].cw;
  edges[e].cw= xcw;
  edges[xcw].ccw= e;
  edges[e].ccw= x;
  edges[x].cw= e;
 }
 int orientation(int a, int b, int c) const {
  auto ab= pos[b] - pos[a], ac= pos[c] - pos[a];
  return sgn(cross(ab, ac));
 }
 std::pair<int, int> go_next(int, int ea) const {
  int ap= edges[ea].to;
  int eap= edges[ea ^ 1].ccw;
  return {ap, eap};
 }
 std::pair<int, int> go_prev(int, int ea) const {
  int ap= edges[edges[ea].cw].to;
  int eap= edges[ea].cw ^ 1;
  return {ap, eap};
 }
 std::tuple<int, int, int, int> go_bottom(int a, int ea, int b, int eb) const {
  while(true) {
   auto [ap, eap]= go_prev(a, ea);
   if(orientation(b, a, ap) > 0) {
    a= ap, ea= eap;
    continue;
   }
   auto [bp, ebp]= go_next(b, eb);
   if(orientation(a, b, bp) < 0) {
    b= bp, eb= ebp;
    continue;
   }
   break;
  }
  return {a, ea, b, eb};
 }
 // 凸包の上を 1 周して、axis の順で最初 (to_min) か最後の頂点と、そこから出る凸包の辺を返す。
 std::pair<int, int> extreme(int a, int ea, bool to_min, int axis) const {
  std::pair<int, int> ans= {a, ea};
  int p= a, ep= ea;
  do {
   std::tie(p, ep)= go_next(p, ep);
   if(to_min ? before(pos[p], pos[ans.first], axis) : before(pos[ans.first], pos[p], axis)) ans= {p, ep};
  } while(ep != ea);
  return ans;
 }
 std::pair<int, int> merge(int a, int ea, int b, int eb, int axis) {
  std::tie(a, ea)= extreme(a, ea, false, axis);
  std::tie(b, eb)= extreme(b, eb, true, axis);
  auto [al, eal, bl, ebl]= go_bottom(a, ea, b, eb);
  auto [bu, ebu, au, eau]= go_bottom(b, eb, a, ea);
  ebl= edges[ebl].cw;
  ebu= edges[ebu].cw;
  auto [abl, bal]= new_edge(al, bl);
  insert_cw_after(abl, eal);
  insert_ccw_after(bal, ebl);
  if(al == au) eau= abl;
  if(bl == bu) ebu= bal;
  int ap= al, eap= eal;
  int bp= bl, ebp= ebl;
  while(ap != au || bp != bu) {
   int a2= edges[eap].to;
   int b2= edges[ebp].to;
   int nxeap= edges[eap].ccw;
   int nxebp= edges[ebp].cw;
   if(eap != eau && nxeap != abl) {
    int a1= edges[nxeap].to;
    if(inside_circumcircle(pos[ap], pos[bp], pos[a2], pos[a1])) {
     erase_edge_pair(eap);
     eap= nxeap;
     continue;
    }
   }
   if(ebp != ebu && nxebp != bal) {
    int b1= edges[nxebp].to;
    if(inside_circumcircle(pos[b2], pos[ap], pos[bp], pos[b1])) {
     erase_edge_pair(ebp);
     ebp= nxebp;
     continue;
    }
   }
   bool choose_a= ebp == ebu;
   if(eap != eau && ebp != ebu) {
    if(orientation(ap, bp, b2) < 0) choose_a= true;
    else if(orientation(a2, ap, bp) < 0) choose_a= false;
    else choose_a= inside_circumcircle(pos[ap], pos[bp], pos[b2], pos[a2]);
   }
   if(choose_a) {
    nxeap= edges[eap ^ 1].ccw;
    auto [hab, hba]= new_edge(a2, bp);
    insert_cw_after(hab, nxeap);
    insert_ccw_after(hba, ebp);
    eap= nxeap, ap= a2;
   } else {
    nxebp= edges[ebp ^ 1].cw;
    auto [hba, hab]= new_edge(b2, ap);
    insert_ccw_after(hba, nxebp);
    insert_cw_after(hab, eap);
    ebp= nxebp, bp= b2;
   }
  }
  return {al, abl};
 }
 // 点 pos[l, r) (arrange と同じ分け方で、axis の順に左右に分かれている) を分割し、凸包の頂点と辺を 1 組返す。
 std::pair<int, int> solve_range(int l, int r, int axis) {
  if(r - l == 2) {
   int u= l, v= l + 1;
   auto [uv, vu]= new_edge(u, v);
   return {u, uv};
  }
  if(r - l == 3) {
   int u= l, v= l + 1, w= l + 2;
   auto [uv, vu]= new_edge(u, v);
   auto [vw, wv]= new_edge(v, w);
   int ccw= orientation(u, v, w);
   if(ccw == 0) insert_ccw_after(vu, vw);
   if(ccw > 0) {
    auto [uw, wu]= new_edge(u, w);
    insert_cw_after(uv, uw);
    insert_cw_after(vw, vu);
    insert_cw_after(wu, wv);
    return {u, uv};
   }
   if(ccw < 0) {
    auto [uw, wu]= new_edge(u, w);
    insert_ccw_after(uv, uw);
    insert_ccw_after(vw, vu);
    insert_ccw_after(wu, wv);
    return {v, vu};
   }
   return {u, uv};
  }
  int m= (l + r) / 2;
  auto [a, ea]= solve_range(l, m, axis ^ 1);
  auto [b, eb]= solve_range(m, r, axis ^ 1);
  return merge(a, ea, b, eb, axis);
 }
 // x[0, n) は axis = 0 の順、y[0, n) は axis = 1 の順に並んだ同じ点の集合。solve_range が分ける形 (axis の順の前半と
 // 後半に分け、それぞれを向きを変えて繰り返す) に並べたものを x[0, n) に書く。分けるときは、axis の順の列は前後に
 // 切るだけで、もう一方の列は中央の点と比べて安定に分ける。t は n 個の作業の配列。
 static void arrange(std::pair<P, int>* x, std::pair<P, int>* y, std::pair<P, int>* t, int n, int axis) {
  if(n <= 3) {
   if(axis) std::copy(y, y + n, x);
   return;
  }
  const int h= n / 2;
  std::pair<P, int>*s= axis ? y : x, *o= axis ? x : y;
  const P mid= s[h].first;
  int a= 0, b= h;
  for(int i= 0; i < n; ++i) {
   const bool left= before(o[i].first, mid, axis);
   t[left ? a : b]= o[i];
   a+= left, b+= !left;
  }
  std::copy(t, t + n, o);
  arrange(x, y, t, h, axis ^ 1), arrange(x + h, y + h, t + h, n - h, axis ^ 1);
 }
 // 点を (x, y) の順 (axis = 0) か (y, -x) の順 (axis = 1) に並べる。同じ座標の点は元の順のまま。
 static void sort_points(std::vector<std::pair<P, int>>& a, int axis) {
  if constexpr(std::is_integral_v<K> && sizeof(K) <= 8) {
   if(!a.empty()) {
    K x0= a[0].first.x, x1= x0, y0= a[0].first.y, y1= y0;
    for(const auto& [p, i]: a) x0= std::min(x0, p.x), x1= std::max(x1, p.x), y0= std::min(y0, p.y), y1= std::max(y1, p.y);
    const auto ux= [](K v) { return (unsigned long long)v; };
    const int xw= std::bit_width(ux(x1) - ux(x0)), yw= std::bit_width(ux(y1) - ux(y0));
    if(xw + yw <= 64) {
     const auto join= [](unsigned long long hi, unsigned long long lo, int w) { return w < 64 ? hi << w | lo : lo; };
     if(axis == 0) radix_sort(a, [=](const std::pair<P, int>& p) { return join(ux(p.first.x) - ux(x0), ux(p.first.y) - ux(y0), yw); });
     else radix_sort(a, [=](const std::pair<P, int>& p) { return join(ux(p.first.y) - ux(y0), ux(x1) - ux(p.first.x), xw); });
     return;
    }
   }
  }
  std::stable_sort(a.begin(), a.end(), [axis](const std::pair<P, int>& p, const std::pair<P, int>& q) { return before(p.first, q.first, axis); });
 }
 explicit Builder(const std::vector<P>& ps) {
  const int n= (int)ps.size();
  std::vector<std::pair<P, int>> a(n);
  for(int i= 0; i < n; ++i) a[i]= {ps[i], i};
  sort_points(a, 0);
  int m= 0;
  for(const auto& p: a) {
   if(m && a[m - 1].first == p.first) dup.emplace_back(p.second, a[m - 1].second);
   else a[m++]= p;
  }
  if(m < 2) return;
  a.resize(m);
  {
   std::vector<std::pair<P, int>> y= a, t(m);
   sort_points(y, 1);
   arrange(a.data(), y.data(), t.data(), m, 0);
  }
  pos.resize(m);
  for(int i= 0; i < m; ++i) pos[i]= a[i].first;
  edges.reserve(std::size_t(6) * m);
  solve_range(0, m, 0);
  for(Edge& e: edges)
   if(e.to >= 0) e.to= a[e.to].second;
 }
 std::vector<std::pair<int, int>> get_edges() const {
  std::vector<std::pair<int, int>> res;
  res.reserve(edges.size() / 2 + dup.size());
  for(int e= 0; e < (int)edges.size(); e+= 2)
   if(edges[e].to >= 0) res.emplace_back(edges[e ^ 1].to, edges[e].to);
  res.insert(res.end(), dup.begin(), dup.end());
  return res;
 }
};
}
template <class K> std::vector<std::pair<int, int>> delaunay_edges(const std::vector<Point<K>>& ps) {
 delaunay_internal::Builder<K> b(ps);
 return b.get_edges();
}
