#pragma once
#include <algorithm>
#include <array>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/geo/Segment.hpp"
#include "neo/base/core/geo/angle.hpp"
#include "neo/base/core/util/sort_unique.hpp"
// 線分の集合を交点で分けて平面グラフを作る。頂点、辺、面を持ち、面の面積と外側かを返す。
// 交差は線分の全ペアで調べ、交点がどの 2 本に乗るかを控えて、線分ごとの頂点の列にする。O(n^2 + k log k) (k は交差するペアの数)。
// 辺は両方向に持ち、e と e ^ 1 が同じ辺の逆方向。
// 頂点は、整数なら座標の exact な一致で、浮動小数なら sgn の EPS で同じ点とみなしてまとめる。同じ交点でも、違う線分の組から
// 計算すると末尾の bit が違うので、exact の一致だけでまとめると頂点が分かれて面が壊れる。
template <class K> class SegmentArrangement {
 std::vector<Point<K>> ps;
 std::vector<int> dst, pr, nx, icf, cmp, g, pos;
 // x < y か。浮動小数は、差が EPS より大きいときだけ真。
 static bool less(const K& x, const K& y) {
  if constexpr(std::is_floating_point_v<K>) return sgn(x - y) < 0;
  else return x < y;
 }
 // 浮動小数の座標を、差が EPS 以下で続く値のまとまりごとに、その最小の値にそろえる。
 template <class C> static void snap(std::vector<Point<K>>& a, C c) {
  std::vector<K*> v;
  v.reserve(a.size());
  for(auto& p: a) v.push_back(&(p.*c));
  std::sort(v.begin(), v.end(), [](const K* x, const K* y) { return *x < *y; });
  K last= K(), low= K();
  for(std::size_t i= 0; i < v.size(); ++i) {
   const K x= *v[i];
   if(!i || less(last, x)) low= x;
   last= x, *v[i]= low;
  }
 }
public:
 explicit SegmentArrangement(const std::vector<Segment<K>>& ss) {
  const int k= ss.size();
  // raw[i] は線分 who[i][0] と who[i][1] に乗る点。端点は同じ番号を 2 つ並べる。
  std::vector<Point<K>> raw;
  std::vector<std::array<int, 2>> who;
  std::vector<std::array<K, 4>> box(k);  // x と y の最小と最大
  for(int i= 0; i < k; ++i) {
   const auto &p= ss[i].p, &q= ss[i].q;
   box[i]= {std::min(p.x, q.x), std::max(p.x, q.x), std::min(p.y, q.y), std::max(p.y, q.y)};
   for(const auto& r: {p, q}) raw.push_back(r), who.push_back({i, i});
  }
  for(int i= 0; i < k; ++i)
   for(int j= 0; j < i; ++j) {
    const auto &a= box[i], &b= box[j];
    if(less(b[1], a[0]) || less(a[1], b[0]) || less(b[3], a[2]) || less(a[3], b[2])) continue;
    for(const auto& r: cross_points(ss[i], ss[j])) raw.push_back(r), who.push_back({i, j});
   }
  if constexpr(std::is_floating_point_v<K>) snap(raw, &Point<K>::x), snap(raw, &Point<K>::y);
  ps= raw, sort_unique(ps);
  const int n= ps.size();
  std::vector<std::vector<int>> l(k);
  for(std::size_t i= 0; i < raw.size(); ++i) {
   const int v= std::lower_bound(ps.begin(), ps.end(), raw[i]) - ps.begin();
   l[who[i][0]].push_back(v);
   if(who[i][0] != who[i][1]) l[who[i][1]].push_back(v);
  }
  // 1 本の線分に乗る頂点は、番号の順 (座標の辞書順) が、線分の上での順になる。
  std::vector<std::pair<int, int>> es;
  for(auto& a: l) {
   sort_unique(a);
   for(std::size_t i= 1; i < a.size(); ++i) es.emplace_back(a[i - 1], a[i]);
  }
  sort_unique(es);
  for(auto [u, v]: es) dst.push_back(u), dst.push_back(v);
  const int m= dst.size();
  pos.assign(n + 1, 0), g.resize(m), icf.assign(m, -1), pr.resize(m), nx.resize(m);
  for(int v: dst) ++pos[v];
  for(int v= 0; v < n; ++v) pos[v + 1]+= pos[v];
  for(int e= m; e--;) g[--pos[dst[e ^ 1]]]= e;
  std::vector<Point<K>> qs(m);
  for(int e= m; e--;) qs[e]= ps[dst[e]] - ps[dst[e ^ 1]];
  AngleComp<K> ac;
  auto cm= [&](int i, int j) { return ac(qs[i], qs[j]); };
  std::vector<int> nxi(m), pri(m);
  for(int v= n; v--;) {
   // 辺の無い頂点は飛ばす。ここで g[pos[v] - 1] を触ると、直前の頂点の並びを壊して
   // e の巡回が閉じなくなる。
   if(pos[v] == pos[v + 1]) continue;
   std::sort(g.begin() + pos[v], g.begin() + pos[v + 1], cm);
   for(int i= pos[v] + 1; i < pos[v + 1]; ++i) nxi[g[i - 1]]= g[i], pri[g[i]]= g[i - 1];
   nxi[g[pos[v + 1] - 1]]= g[pos[v]], pri[g[pos[v]]]= g[pos[v + 1] - 1];
  }
  for(int e= m; e--;) nx[e]= pri[e ^ 1], pr[e]= nxi[e] ^ 1;
  for(int e= m; e--;) {
   if(icf[e] != -1) continue;
   int f= cmp.size(), x= e;
   cmp.push_back(e);
   do {
    icf[x]= f, x= nx[x];
   } while(x != e);
  }
 }
 std::size_t vertex_size() const { return ps.size(); }
 std::size_t face_size() const { return cmp.size(); }
 std::span<const int> out_edges(int v) const { return {g.data() + pos[v], std::size_t(pos[v + 1] - pos[v])}; }
 Point<K> point(int v) const { return ps[v]; }
 // 点 p にある頂点の番号。頂点でない点なら、値に意味は無い。
 int vertex(const Point<K>& p) const {
  return std::partition_point(ps.begin(), ps.end(), [&](const Point<K>& a) { return less(a.x, p.x) || (!less(p.x, a.x) && less(a.y, p.y)); }) - ps.begin();
 }
 int to_v(int e) const { return dst[e]; }
 int from_v(int e) const { return dst[e ^ 1]; }
 int twin(int e) const { return e ^ 1; }
 int next(int e) const { return nx[e]; }
 int prev(int e) const { return pr[e]; }
 int incident_face(int e) const { return icf[e]; }
 int component_e(int f) const { return cmp[f]; }
 wide_t<K> area2(int f) const {
  wide_t<K> a= 0;
  for(int e= cmp[f], ne= nx[e];; ne= nx[e= ne]) {
   a+= cross(ps[dst[e]], ps[dst[ne]]);
   if(ne == cmp[f]) break;
  }
  return a;
 }
 wide_t<K> area(int f) const { return area2(f) / 2; }
 bool is_outside(int f) const { return area2(f) < 0; }
};
