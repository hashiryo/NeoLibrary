#pragma once
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/geo/Point.hpp"
#include "neo/base/core/util/splitmix64.hpp"
// 最小包含円を、円を決める 1〜3 点 (支援集合) として返す。点をランダムな順に足し、いまの円の外に出た点があれば、
// その点を円周に載せた形で作り直す。円が変わったときに円の式を作って使い回す。
// 整数の座標なら、直径と外接円の内外を 1 段広い型 (int 以下の座標は __int128) の行列式で exact に判定する。符号つき整数で、座標の絶対値がすべて 14000 以下なら
// 64 bit で判定する (結果は広い型の判定と同じ)。
// 浮動小数なら、式の値と一緒に丸めの誤差の上限に比例する量を求め、その範囲は円の上とみなす。固定の EPS と比べると、同じ円の上に
// 点が並ぶ入力 (格子など) で、丸めだけで外と判定され、作り直しが何度も起きる。
// 乱数は splitmix64 の固定の種 (0x9E3779B97F4A7C15) を使うので、同じ入力なら同じ結果になる。円の中心と半径は、支援集合から sqrt で
// 作る (中心と半径は浮動小数になる)。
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
// 4 次の式を計算する型。int 以下の座標では wide_t<K> (long long) に収まらないので、__int128 にする。
template <class K> using quad_t= std::conditional_t<std::is_integral_v<K> && (sizeof(K) <= 4), __int128, wide_t<K>>;
// |x|, |y| がこの値以下なら、下の CircleEq の式は 64 bit で溢れない (4 次の式で、絶対値は 192 B^4 以下)。
inline constexpr long long SMALL= 14000;
template <class K> constexpr bool is_small(const Point<K>& p) { return p.x >= -SMALL && p.x <= SMALL && p.y >= -SMALL && p.y <= SMALL; }
// 円を、点 a を原点にした式 f(q) = ux q.x + uy q.y - d |q|^2 (q = p - a、d >= 0) で持つ。f が正なら内、0 なら周上、負なら外。
// T は式を計算する型。浮動小数では、ux、uy、d を作るときの項の絶対値の和 sx、sy、sd も持つ。f の誤差は、f の項の絶対値の和の
// TOL 倍に収まる。
template <class K, class T> struct CircleEq {
 static constexpr bool FL= std::is_floating_point_v<T>;
 static constexpr T TOL= FL ? 64 * std::numeric_limits<T>::epsilon() : T(0);
 Point<K> a;
 T ux= 0, uy= 0, d= 1, sx= 0, sy= 0, sd= 1;
 static constexpr T mag(T x) { return x < 0 ? -x : x; }
 // p だけの円。
 constexpr void one(const Point<K>& p) { a= p, ux= uy= sx= sy= 0, d= sd= 1; }
 // p と q を直径とする円。
 constexpr void two(const Point<K>& p, const Point<K>& q) {
  a= p, ux= T(q.x) - p.x, uy= T(q.y) - p.y, d= sd= 1;
  if constexpr(FL) sx= mag(ux), sy= mag(uy);
 }
 // p, q, r の外接円。一直線なら false を返す (式は使えない)。
 constexpr bool three(const Point<K>& p, const Point<K>& q, const Point<K>& r) {
  a= p;
  const T x1= T(q.x) - p.x, y1= T(q.y) - p.y, x2= T(r.x) - p.x, y2= T(r.y) - p.y;
  const T n1= x1 * x1 + y1 * y1, n2= x2 * x2 + y2 * y2;
  d= x1 * y2 - y1 * x2, ux= y2 * n1 - y1 * n2, uy= x1 * n2 - x2 * n1;
  if(d < 0) d= -d, ux= -ux, uy= -uy;
  if constexpr(FL) sd= mag(x1 * y2) + mag(y1 * x2), sx= mag(y2) * n1 + mag(y1) * n2, sy= mag(x1) * n2 + mag(x2) * n1;
  return d > (FL ? TOL * sd : T(0));
 }
 // +1: 内, 0: 上, -1: 外
 constexpr int side(const Point<K>& p) const {
  const T x= T(p.x) - a.x, y= T(p.y) - a.y, r= x * x + y * y, v= ux * x + uy * y - d * r;
  T e= 0;
  if constexpr(FL) e= TOL * (sx * mag(x) + sy * mag(y) + sd * r);
  return v > e ? 1 : v < -e ? -1 : 0;
 }
};
template <class K> inline constexpr bool use_circle_eq= std::is_signed_v<K> || std::is_floating_point_v<K>;
// 整数の座標の判定。+1: 内, 0: 上, -1: 外
template <class K> constexpr int diameter_side(const Point<K>& a, const Point<K>& b, const Point<K>& p) {
 using W= quad_t<K>;
 W ux= W(p.x) * 2 - a.x - b.x, uy= W(p.y) * 2 - a.y - b.y;
 W lhs= ux * ux + uy * uy, rhs= dist2(a, b);
 return lhs < rhs ? 1 : lhs == rhs ? 0 : -1;
}
// a, b, c の外接円に対する p の、向きを直した incircle 行列式。
template <class K> constexpr quad_t<K> incircle_det(const Point<K>& a, const Point<K>& b, const Point<K>& c, const Point<K>& p) {
 using W= quad_t<K>;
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
 return det > 0 ? 1 : det == 0 ? 0 : -1;
}
}
// 円を決める 1〜3 点。m は点の数で、m = 1 なら a、m = 2 なら a と b を直径とする円、m = 3 なら a, b, c の外接円。
template <class K> struct MecSupport;
template <class K> void mec_reduce_if_collinear(MecSupport<K>& s);
template <class K> struct MecSupport {
 int m= 0;
 Point<K> a, b, c;
 // +1: 円の内, 0: 円の上, -1: 円の外
 constexpr int side(const Point<K>& p) const {
  if(m == 0) return -1;
  if(m == 1) return p == a ? 0 : -1;
  if constexpr(std::is_floating_point_v<K>) {
   mec_internal::CircleEq<K, K> e;
   if(m == 2) return e.two(a, b), e.side(p);
   if(e.three(a, b, c)) return e.side(p);
   MecSupport s= *this;  // 一直線なら、最も遠い 2 点を直径とする円
   return mec_reduce_if_collinear(s), s.side(p);
  } else if constexpr(mec_internal::use_circle_eq<K>) {
   using mec_internal::is_small;
   if(m == 3 && is_small(a) && is_small(b) && is_small(c) && is_small(p))
    if(mec_internal::CircleEq<K, long long> e; e.three(a, b, c)) return e.side(p);
  }
  if(m == 2) return mec_internal::diameter_side(a, b, p);
  return mec_internal::circumcircle_side(a, b, c, p);
 }
};
// a, b, c が一直線なら、最も遠い 2 点を直径とする形に直す。
template <class K> void mec_reduce_if_collinear(MecSupport<K>& s) {
 if(s.m != 3) return;
 if(mec_internal::CircleEq<K, std::conditional_t<std::is_floating_point_v<K>, K, mec_internal::quad_t<K>>> e; e.three(s.a, s.b, s.c)) return;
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
  if(e.side(ps[i]) >= 0) continue;
  s.m= 1, s.a= ps[i], e.one(ps[i]);
  for(int j= 0; j < i; ++j) {
   if(e.side(ps[j]) >= 0) continue;
   s.m= 2, s.a= ps[i], s.b= ps[j], e.two(ps[i], ps[j]);
   for(int k= 0; k < j; ++k) {
    if(e.side(ps[k]) >= 0) continue;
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
 if constexpr(std::is_floating_point_v<K>) return mec_internal::incremental<K>(ps);
 else if constexpr(mec_internal::use_circle_eq<K>) {
  bool small= true;
  for(const auto& p: ps) small&= mec_internal::is_small(p);
  if(small) return mec_internal::incremental<long long>(ps);
  return mec_internal::incremental<mec_internal::quad_t<K>>(ps);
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
