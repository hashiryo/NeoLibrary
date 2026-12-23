#pragma once
#include <algorithm>
#include <limits>
#include <type_traits>
#include <vector>
#include "neo/base/core/geo/Point.hpp"
// 狭義凸多角形の頂点 p_0, ..., p_{n-1} (反時計回り) を受け、各 i について最も遠い頂点 f(i) を返す。
// 行 i の列を i + 1, ..., i + n - 1 (頂点は列を n で割った余り) にすると、行ごとの最大の列は行について単調なので、
// 分割統治で列の範囲を絞る。O(n log n)。単純な回転カリパスは、頂点からの距離が境界に沿って単峰でない多角形で誤る
// (Library Checker の non_unimodal)。
// 頂点は 2 周分を並べて持ち、列の余りを取らない。整数の座標で x と y の幅がどちらも 2^31 - 1 以下なら、左下を原点にした
// 32 bit の座標に直し、距離を 64 bit で比べる。
namespace all_furthest_neighbors_internal {
// q は頂点を 2 周分並べたもの。行 [rl, rr) の答えを、列の範囲 [cl, cr) から求める。
template <class P, class F> void solve(const P* q, int n, int rl, int rr, int cl, int cr, const F& dist, int* out) {
 while(rl < rr) {
  const int row= (rl + rr) / 2, lo= std::max(cl, row + 1), hi= std::min(cr, row + n);
  const P p= q[row];
  int at= lo;
  auto best= dist(p, q[lo]);
  for(int c= lo + 1; c < hi; ++c)
   if(const auto d= dist(p, q[c]); best < d) best= d, at= c;
  out[row]= at < n ? at : at - n;
  solve(q, n, rl, row, cl, at + 1, dist, out);
  rl= row + 1, cl= at;
 }
}
}  // namespace all_furthest_neighbors_internal
// ps は狭義凸多角形の頂点を反時計回りに並べたもの。n >= 3 を前提にする。
template <class K> std::vector<int> all_furthest_neighbors(const std::vector<Point<K>>& ps) {
 using all_furthest_neighbors_internal::solve;
 const int n= ps.size();
 std::vector<int> ans(n);
 if constexpr(std::is_integral_v<K>) {
  K x0= ps[0].x, y0= ps[0].y, x1= x0, y1= y0;
  for(const auto& p: ps) x0= std::min(x0, p.x), x1= std::max(x1, p.x), y0= std::min(y0, p.y), y1= std::max(y1, p.y);
  constexpr int LIM= std::numeric_limits<int>::max();
  if(wide_t<K>(x1) - x0 <= LIM && wide_t<K>(y1) - y0 <= LIM) {
   struct P {
    int x, y;
   };
   std::vector<P> q(2 * n);
   for(int i= 0; i < n; ++i) q[i]= q[i + n]= {int(ps[i].x - x0), int(ps[i].y - y0)};
   auto d2= [](P a, P b) {
    const long long dx= b.x - a.x, dy= b.y - a.y;
    return dx * dx + dy * dy;
   };
   solve(q.data(), n, 0, n, 0, 2 * n - 1, d2, ans.data());
   return ans;
  }
 }
 std::vector<Point<K>> q(ps);
 q.insert(q.end(), ps.begin(), ps.end());
 solve(q.data(), n, 0, n, 0, 2 * n - 1, [](const Point<K>& a, const Point<K>& b) { return dist2(a, b); }, ans.data());
 return ans;
}
