#pragma once
#include <cassert>
#include <vector>
#include "neo/base/core/geo/Point.hpp"
// 多角形の重心 (仮の名前)。頂点を境界順に並べた多角形について、三角形の面積と重心の接頭和を前計算し、
// 全体の重心と、2 頂点 u、v を結ぶ弦で切った部分多角形の重心を O(1) で返す。
// 部分多角形は、頂点 u から境界に沿って v まで進む鎖 (u、u+1、...、v。n を法とする) と弦 v -> u が囲む多角形。
// 頂点は時計回りでも反時計回りでもよい。反時計回りのときは、頂点 u から頂点 v へ向かう直線の右側の部分多角形になる。
// 整数の座標では、面積と重心の接頭和を 2 段広い整数 (int と long long なら __int128) で正確に持ち、返すときに long double に直す。
template <class K> class PolygonCentroid {
 using W= wide_t<wide_t<K>>;
 int n_= 0;
 long double x0_= 0, y0_= 0;
 std::vector<Point<W>> r_;
 std::vector<W> sa_, sx_, sy_;
 W chain(const std::vector<W>& z, int u, int v) const { return u <= v ? z[v] - z[u] : (z[n_] - z[u]) + z[v]; }
 Point<long double> make_centroid(W a2, W mx, W my) const {
  assert(a2 != 0);
  const long double d= 3.0L * (long double)a2;
  return Point<long double>(x0_ + (long double)mx / d, y0_ + (long double)my / d);
 }
 public:
 PolygonCentroid()= default;
 explicit PolygonCentroid(const std::vector<Point<K>>& ps) {
  n_= (int)ps.size();
  assert(n_ >= 3);
  x0_= (long double)ps[0].x, y0_= (long double)ps[0].y;
  r_.resize(n_);
  for(int i= 0; i < n_; ++i) r_[i]= Point<W>(W(ps[i].x) - W(ps[0].x), W(ps[i].y) - W(ps[0].y));
  sa_.assign(n_ + 1, W(0)), sx_.assign(n_ + 1, W(0)), sy_.assign(n_ + 1, W(0));
  for(int i= 0; i < n_; ++i) {
   const Point<W>& a= r_[i];
   const Point<W>& b= r_[i + 1 == n_ ? 0 : i + 1];
   const W cr= a.x * b.y - a.y * b.x;
   sa_[i + 1]= sa_[i] + cr;
   sx_[i + 1]= sx_[i] + cr * (a.x + b.x);
   sy_[i + 1]= sy_[i] + cr * (a.y + b.y);
  }
 }
 // 多角形全体の重心。
 Point<long double> centroid() const { return make_centroid(sa_[n_], sx_[n_], sy_[n_]); }
 // 頂点 u から境界に沿って頂点 v まで進む鎖と弦 v -> u が囲む部分多角形の重心。u != v。
 Point<long double> centroid(int u, int v) const {
  assert(0 <= u && u < n_), assert(0 <= v && v < n_ && u != v);
  W a2= chain(sa_, u, v), mx= chain(sx_, u, v), my= chain(sy_, u, v);
  const Point<W>& pv= r_[v];
  const Point<W>& pu= r_[u];
  const W cr= pv.x * pu.y - pv.y * pu.x;
  a2+= cr, mx+= cr * (pv.x + pu.x), my+= cr * (pv.y + pu.y);
  return make_centroid(a2, mx, my);
 }
};
