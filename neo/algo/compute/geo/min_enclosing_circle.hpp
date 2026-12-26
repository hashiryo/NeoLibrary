#pragma once
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/geo/Point.hpp"
#include "neo/base/core/util/splitmix64.hpp"
// 最小包含円を、円を決める 1〜3 点 (支援集合) として返す。点をランダムな順に足し、いまの円の外に出た点があれば、
// その点を円周に載せた形で作り直す。整数の座標なら、直径と外接円の内外を 1 段広い型の行列式で exact に判定する。
// 浮動小数なら sgn の EPS で判定する。符号つき整数の座標では、円が変わったときに円の式を作って使い回し、
// 座標の絶対値がすべて 14000 以下なら 64 bit で判定する (結果は広い型の判定と同じ)。乱数は splitmix64 の固定の種 (0x9E3779B97F4A7C15) を使うので、
// 同じ入力なら同じ結果になる。円の中心と半径は、支援集合から sqrt で作る (中心と半径は浮動小数になる)。
namespace mec_internal {
using u64= unsigned long long;
template <class K> void shuffle(std::vector<Point<K>>& a, u64 seed= 0x9E3779B97F4A7C15ULL) {
 if(a.size() <= 1) return;
 splitmix64_internal::SplitMix64 rng(seed);
 for(int i= (int)a.size() - 1; i >= 1; --i) {
  u64 r= rng.next();
  int j= (int)(r % (u64)(i + 1));
  if(i != j) std::swap(a[i], a[j]);
 }
}
// |x|, |y| がこの値以下なら、下の CircleEq の式は 64 bit で溢れない (4 次の式で、絶対値は 192 B^4 以下)。
inline constexpr long long SMALL= 14000;
template <class K> constexpr bool is_small(const Point<K>& p) { return p.x >= -SMALL && p.x <= SMALL && p.y >= -SMALL && p.y <= SMALL; }
// 円を、点 a を原点にした式 f(q) = ux q.x + uy q.y - d |q|^2 (q = p - a、d > 0) で持つ。f が正なら内、0 なら周上、負なら外。
// T は式を計算する型。
template <class K, class T> struct CircleEq {
 Point<K> a;
 T ux= 0, uy= 0, d= 1;
 // p だけの円。
 constexpr void one(const Point<K>& p) { a= p, ux= 0, uy= 0, d= 1; }
 // p と q を直径とする円。
 constexpr void two(const Point<K>& p, const Point<K>& q) { a= p, ux= T(q.x) - p.x, uy= T(q.y) - p.y, d= 1; }
 // p, q, r の外接円。一直線なら d = 0 になるので、呼ぶ側で避ける。
 constexpr void three(const Point<K>& p, const Point<K>& q, const Point<K>& r) {
  a= p;
  T x1= T(q.x) - p.x, y1= T(q.y) - p.y, x2= T(r.x) - p.x, y2= T(r.y) - p.y;
  T n1= x1 * x1 + y1 * y1, n2= x2 * x2 + y2 * y2;
  d= x1 * y2 - y1 * x2, ux= y2 * n1 - y1 * n2, uy= x1 * n2 - x2 * n1;
  if(d < 0) d= -d, ux= -ux, uy= -uy;
 }
 constexpr T value(const Point<K>& p) const {
  T x= T(p.x) - a.x, y= T(p.y) - a.y;
  return ux * x + uy * y - d * (x * x + y * y);
 }
};
template <class K> inline constexpr bool use_circle_eq= std::is_integral_v<K> && std::is_signed_v<K>;
// +1: 内, 0: 上, -1: 外
template <class K> constexpr int diameter_side(const Point<K>& a, const Point<K>& b, const Point<K>& p) {
 using W= wide_t<K>;
 W ux= W(p.x) * 2 - a.x - b.x, uy= W(p.y) * 2 - a.y - b.y;
 W lhs= ux * ux + uy * uy, rhs= dist2(a, b);
 if constexpr(std::is_floating_point_v<K>) return -sgn(lhs - rhs);
 else return lhs < rhs ? 1 : lhs == rhs ? 0 : -1;
}
// a, b, c の外接円に対する p の、向きを直した incircle 行列式。
template <class K> constexpr wide_t<K> incircle_det(const Point<K>& a, const Point<K>& b, const Point<K>& c, const Point<K>& p) {
 using W= wide_t<K>;
 W ax= a.x - p.x, ay= a.y - p.y;
 W bx= b.x - p.x, by= b.y - p.y;
 W cx= c.x - p.x, cy= c.y - p.y;
 W A= ax * ax + ay * ay, B= bx * bx + by * by, C= cx * cx + cy * cy;
 return ax * (by * C - cy * B) - ay * (bx * C - cx * B) + A * (bx * cy - by * cx);
}
// +1: 内, 0: 上, -1: 外。a, b, c が一直線なら、最も遠い 2 点を直径とする円で判定する。
template <class K> constexpr int circumcircle_side(const Point<K>& a, const Point<K>& b, const Point<K>& c, const Point<K>& p) {
 int s= sgn(cross(b - a, c - a));
 if(s == 0) {
  auto dab= dist2(a, b), dbc= dist2(b, c), dac= dist2(a, c);
  if(dab >= dbc && dab >= dac) return diameter_side(a, b, p);
  if(dbc >= dab && dbc >= dac) return diameter_side(b, c, p);
  return diameter_side(a, c, p);
 }
 auto det= incircle_det(a, b, c, p);
 if(s < 0) det= -det;
 if constexpr(std::is_floating_point_v<K>) return sgn(det);
 else return det > 0 ? 1 : det == 0 ? 0 : -1;
}
}
// 円を決める 1〜3 点。m は点の数で、m = 1 なら a、m = 2 なら a と b を直径とする円、m = 3 なら a, b, c の外接円。
template <class K> struct MecSupport {
 int m= 0;
 Point<K> a, b, c;
 // +1: 円の内, 0: 円の上, -1: 円の外
 constexpr int side(const Point<K>& p) const {
  if(m == 0) return -1;
  if(m == 1) return p == a ? 0 : -1;
  if constexpr(mec_internal::use_circle_eq<K>) {
   using mec_internal::is_small;
   if(m == 3 && is_small(a) && is_small(b) && is_small(c) && is_small(p)) {
    mec_internal::CircleEq<K, long long> e;
    e.three(a, b, c);
    if(e.d != 0) {
     long long v= e.value(p);
     return v > 0 ? 1 : v == 0 ? 0 : -1;
    }
   }
  }
  if(m == 2) return mec_internal::diameter_side(a, b, p);
  return mec_internal::circumcircle_side(a, b, c, p);
 }
};
// a, b, c が一直線なら、最も遠い 2 点を直径とする形に直す。
template <class K> void mec_reduce_if_collinear(MecSupport<K>& s) {
 if(s.m != 3) return;
 if(sgn(cross(s.b - s.a, s.c - s.a)) != 0) return;
 auto dab= dist2(s.a, s.b), dbc= dist2(s.b, s.c), dac= dist2(s.a, s.c);
 if(dab >= dbc && dab >= dac) s.m= 2;
 else if(dbc >= dab && dbc >= dac) s.m= 2, s.a= s.b, s.b= s.c;
 else s.m= 2, s.b= s.c;
}
namespace mec_internal {
// 並べ替えた点を順に足す。内外は CircleEq で判定する。
template <class T, class K> MecSupport<K> incremental(const std::vector<Point<K>>& ps) {
 MecSupport<K> s;
 if(ps.empty()) return s;
 CircleEq<K, T> e;
 s.m= 1, s.a= ps[0], e.one(ps[0]);
 for(int i= 1; i < (int)ps.size(); ++i) {
  if(e.value(ps[i]) >= 0) continue;
  s.m= 1, s.a= ps[i], e.one(ps[i]);
  for(int j= 0; j < i; ++j) {
   if(e.value(ps[j]) >= 0) continue;
   s.m= 2, s.a= ps[i], s.b= ps[j], e.two(ps[i], ps[j]);
   for(int k= 0; k < j; ++k) {
    if(e.value(ps[k]) >= 0) continue;
    s.m= 3, s.a= ps[i], s.b= ps[j], s.c= ps[k];
    mec_reduce_if_collinear(s);
    if(s.m == 3) e.three(s.a, s.b, s.c);
    else e.two(s.a, s.b);
   }
  }
 }
 return s;
}
}
template <class K> MecSupport<K> min_enclosing_circle(std::vector<Point<K>> ps) {
 mec_internal::shuffle(ps);
 if constexpr(mec_internal::use_circle_eq<K>) {
  bool small= true;
  for(const auto& p: ps) small&= mec_internal::is_small(p);
  if(small) return mec_internal::incremental<long long>(ps);
  return mec_internal::incremental<wide_t<K>>(ps);
 }
 MecSupport<K> s;
 for(int i= 0; i < (int)ps.size(); ++i) {
  if(s.side(ps[i]) >= 0) continue;
  s.m= 1, s.a= ps[i];
  for(int j= 0; j < i; ++j) {
   if(s.side(ps[j]) >= 0) continue;
   s.m= 2, s.a= ps[i], s.b= ps[j];
   for(int k= 0; k < j; ++k) {
    if(s.side(ps[k]) >= 0) continue;
    s.m= 3, s.a= ps[i], s.b= ps[j], s.c= ps[k];
    mec_reduce_if_collinear(s);
   }
  }
 }
 return s;
}
