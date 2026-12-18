#pragma once
#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>
#include <vector>
#include "neo/base/core/geo/Circle.hpp"
#include "neo/base/ds/set/UnionFind.hpp"
// 円の和集合の面積。各円の周のうち、他のどの円の内側にも入らない弧を集め、Green の定理で面積にする。
// O(N^2 log N)。R は浮動小数。同じ円は先に 1 つにする。
// 弧の寄与は、交わる円の成分ごとに、弧を残した円の中心の外接矩形の中心を基準点にして足す。
// 中心の座標が半径に比べて大きいと、原点からの座標で足したとき大きい項どうしが打ち消し合って桁が落ちるため。
template <class R> R union_of_circles_area(std::vector<Circle<R>> cs) {
 const R tau= 2 * std::numbers::pi_v<R>;
 std::sort(cs.begin(), cs.end(), [](const Circle<R>& a, const Circle<R>& b) {
  if(a.o.x != b.o.x) return a.o.x < b.o.x;
  if(a.o.y != b.o.y) return a.o.y < b.o.y;
  return a.r < b.r;
 });
 cs.erase(std::unique(cs.begin(), cs.end(), [](const Circle<R>& a, const Circle<R>& b) { return a.o == b.o && a.r == b.r; }), cs.end());
 const int n= cs.size();
 UnionFind uf(n);
 std::vector<R> sector(n, 0), qx(n, 0), qy(n, 0);
 std::vector<char> has_arc(n, 0);
 R ans= 0;
 for(int i= 0; i < n; ++i) {
  const R ri= cs[i].r;
  std::vector<std::pair<R, R>> iv;
  bool covered= false;
  for(int j= 0; j < n; ++j) {
   if(i == j) continue;
   const R rj= cs[j].r, d= dist(cs[i].o, cs[j].o);
   // i が j の中にあるなら、i の周は 1 点を除いて j の内側。
   if(sgn(d + ri - rj) <= 0) {
    covered= true;
    break;
   }
   // j が i の中、または外で離れるなら、i の周は j に覆われない。
   if(sgn(d + rj - ri) <= 0 || sgn(d - (ri + rj)) >= 0) continue;
   // 弧を残す円どうしは、周が交わるなら同じ成分。周が交わることは両方の番号から 1 回だけ見る。
   if(i < j) uf.unite(i, j);
   // i の周のうち j の内側に入る偏角の区間。
   R c= (ri * ri + d * d - rj * rj) / (2 * ri * d);
   c= std::clamp(c, R(-1), R(1));
   R a= std::atan2(cs[j].o.y - cs[i].o.y, cs[j].o.x - cs[i].o.x) - std::acos(c);
   R b= a + 2 * std::acos(c);
   a= std::fmod(a, tau), a+= a < 0 ? tau : 0;
   b= std::fmod(b, tau), b+= b < 0 ? tau : 0;
   if(a <= b) iv.emplace_back(a, b);
   else iv.emplace_back(a, tau), iv.emplace_back(0, b);
  }
  if(covered || iv.empty()) {
   if(!covered) ans+= std::numbers::pi_v<R> * ri * ri;
   continue;
  }
  std::sort(iv.begin(), iv.end());
  R prev= 0;
  R s= 0, ax= 0, ay= 0;
  auto add_arc= [&](R a, R b) {
   s+= ri * ri * (b - a);
   ax+= ri * (std::cos(b) - std::cos(a));
   ay+= ri * (std::sin(b) - std::sin(a));
  };
  for(auto [a, b]: iv) {
   if(b <= prev) continue;
   if(a > prev) add_arc(prev, a);
   prev= std::max(prev, b);
  }
  if(prev < tau) add_arc(prev, tau);
  sector[i]= s, qx[i]= ax, qy[i]= ay, has_arc[i]= 1;
 }
 // 成分ごとの基準点。弧を持つ円の中心の外接矩形の中心をとる。
 std::vector<R> lx(n), rx(n), ly(n), ry(n);
 std::vector<char> inited(n, 0);
 for(int i= 0; i < n; ++i) {
  if(!has_arc[i]) continue;
  const int r= uf.find(i);
  if(!inited[r]) lx[r]= rx[r]= cs[i].o.x, ly[r]= ry[r]= cs[i].o.y, inited[r]= 1;
  else lx[r]= std::min(lx[r], cs[i].o.x), rx[r]= std::max(rx[r], cs[i].o.x), ly[r]= std::min(ly[r], cs[i].o.y), ry[r]= std::max(ry[r], cs[i].o.y);
 }
 for(int i= 0; i < n; ++i) {
  if(!has_arc[i]) continue;
  const int r= uf.find(i);
  const R x= cs[i].o.x - (lx[r] + rx[r]) / 2, y= cs[i].o.y - (ly[r] + ry[r]) / 2;
  ans+= (sector[i] + x * qy[i] - y * qx[i]) / 2;
 }
 return ans;
}
