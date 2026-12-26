#pragma once
#include <algorithm>
#include <deque>
#include <vector>
#include "neo/base/core/geo/Convex.hpp"
// 半平面 {x : cross(d, x - p) >= 0} (Line の左側) の共通部分を O(N log N) で作る。半平面を向きで並べ、
// 両端から要らなくなった半平面を落とす。K は浮動小数 (交点が有理数になるため)。共通部分の面積が 0 なら
// 空の Convex を返す。共通部分が有界でないときは閉じた多角形にならないので、呼ぶ側で有界にしてから渡す。
namespace half_plane_intersection_internal {
using geo_internal::cross_sgn;
using geo_internal::relative_eps;
// 向きの半周。atan2 の (-pi, pi] の代わりに、[0, 2pi) の順に並べるための 0/1。
// 浮動小数では成分の大きさを向きの長さ |d| と比べ、|d.y| <= relative_eps * |d| なら 0 とみなす。
template <class K> int half(const Point<K>& d) {
 if constexpr(std::is_floating_point_v<K>) {
  constexpr double eps= (double)relative_eps;
  const double x= (double)d.x, y= (double)d.y;
  const double bound= eps * eps * (x * x + y * y);
  if(y * y > bound) return y < 0;
  if(x * x <= bound) return 0;
  return x < 0;
 } else return sgn(d.y) < 0 || (sgn(d.y) == 0 && sgn(d.x) < 0);
}
// 向きの順。同じ半周なら cross > 0 が前。浮動小数では cross / (|a| |b|) を relative_eps と比べる。
template <class K> bool angle_less(const Point<K>& a, const Point<K>& b) {
 if(int ha= half(a), hb= half(b); ha != hb) return ha < hb;
 return cross_sgn(a, b) > 0;
}
// 同じ向きか (平行で、向きが逆でない)。浮動小数では cross / (|a| |b|) を relative_eps と比べ、内積の符号で向きを見る。
template <class K> bool same_direction(const Line<K>& l, const Line<K>& m) {
 if constexpr(std::is_floating_point_v<K>) return !cross_sgn(l.d, m.d) && dot(l.d, m.d) > 0;
 else return !sgn(cross(l.d, m.d)) && sgn(dot(l.d, m.d)) > 0;
}
// 直線 l の右側にあるか。浮動小数では直線までの符号付き距離 cross(l.d, p - l.p) / |l.d| を EPS と比べる。
template <class K> bool on_right(const Line<K>& l, const Point<K>& p) {
 if constexpr(std::is_floating_point_v<K>) {
  constexpr double eps= 1e-9;
  const double cr= (double)cross(l.d, p - l.p);
  const double x= (double)l.d.x, y= (double)l.d.y;
  return cr < 0 && cr * cr > eps * eps * (x * x + y * y);
 } else return sgn(cross(l.d, p - l.p)) < 0;
}
// 同じ向きなら、相手の境界の点が自分の外側にある方がきつい (係数の大きさによらない)。
template <class K> bool tighter(const Line<K>& l, const Line<K>& m) { return on_right(l, m.p); }
// 平行でない 2 直線の交点。
template <class K> Point<K> cross_point(const Line<K>& l, const Line<K>& m) {
 K a= cross(l.d, m.d), b= cross(m.p - l.p, m.d);
 return l.p + b / a * l.d;
}
// 向きの順に並んだ半平面。隣り合う同じ向きはきつい方だけ残す。
template <class K> std::vector<Line<K>> merge_same_direction(std::vector<Line<K>> ls) {
 std::vector<Line<K>> us;
 for(const auto& l: ls) {
  if(!us.empty() && same_direction(us.back(), l)) {
   if(tighter(l, us.back())) us.back()= l;
  } else us.push_back(l);
 }
 return us;
}
// 向きの順に並んだ半平面の共通部分。両端から要らない半平面を落とす。
template <class K> Convex<K> solve(std::vector<Line<K>> ls) {
 using P= Point<K>;
 using L= Line<K>;
 ls= merge_same_direction(std::move(ls));
 std::deque<L> q;
 for(const L& l: ls) {
  while(q.size() >= 2 && on_right(l, cross_point(q[q.size() - 2], q.back()))) q.pop_back();
  while(q.size() >= 2 && on_right(l, cross_point(q[0], q[1]))) q.pop_front();
  q.push_back(l);
 }
 while(q.size() >= 3 && on_right(q[0], cross_point(q[q.size() - 2], q.back()))) q.pop_back();
 while(q.size() >= 3 && on_right(q.back(), cross_point(q[0], q[1]))) q.pop_front();
 if(q.size() < 3) return Convex<K>();
 std::vector<P> ps;
 for(int i= q.size(); i--;) ps.emplace_back(cross_point(q[i], q[(i + 1) % q.size()]));
 Convex<K> res(ps);
 if(res.size() < 3 || res.area2() == 0) return Convex<K>();  // 面積が 0 なら空を返す (点や線分に潰れたとき)
 return res;
}
}
template <class K> Convex<K> half_plane_intersection(std::vector<Line<K>> ls) {
 if constexpr(std::is_floating_point_v<K>) {
  using Dir= Point<double>;
  constexpr double eps= (double)geo_internal::relative_eps;
  const int n= (int)ls.size();
  std::vector<Dir> ds(n);
  for(int i= 0; i < n; ++i) {
   const double x= (double)ls[i].d.x, y= (double)ls[i].d.y;
   const double len= std::sqrt(x * x + y * y);
   ds[i]= Dir{x / len, y / len};
  }
  std::vector<int> idx(n);
  for(int i= 0; i < n; ++i) idx[i]= i;
  auto half_of= [&](int i) {
   const Dir& d= ds[i];
   return d.y < -eps || (d.y <= eps && d.x < -eps);
  };
  auto mid= std::partition(idx.begin(), idx.end(), [&](int i) { return !half_of(i); });
  auto less= [&](int i, int j) {
   const Dir &a= ds[i], &b= ds[j];
   return a.x * b.y - a.y * b.x > eps;
  };
  std::sort(idx.begin(), mid, less);
  std::sort(mid, idx.end(), less);
  std::vector<Line<K>> sorted;
  sorted.reserve(n);
  for(int i: idx) sorted.push_back(ls[i]);
  return half_plane_intersection_internal::solve(std::move(sorted));
 } else {
  auto mid= std::partition(ls.begin(), ls.end(), [](const Line<K>& l) { return !half_plane_intersection_internal::half(l.d); });
  auto less= [](const Line<K>& a, const Line<K>& b) { return geo_internal::cross_sgn(a.d, b.d) > 0; };
  std::sort(ls.begin(), mid, less);
  std::sort(mid, ls.end(), less);
  return half_plane_intersection_internal::solve(std::move(ls));
 }
}
