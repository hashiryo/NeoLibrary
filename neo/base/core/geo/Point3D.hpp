#pragma once
#include <istream>
#include <ostream>
#include <type_traits>
#include "neo/base/core/geo/Point.hpp"
// 3 次元の点。K は整数型を想定する。整数なら dot、cross、orient3d を wide_t<K> で計算するので、
// 符号の判定は exact になる。wide_t<K> は Point.hpp のものをそのまま使う (int -> long long、
// long long -> __int128)。浮動小数の型も通るが、向きの判定は exact ではない。
// orient3d(a, b, c, d) は (b - a) . ((c - a) x (d - a)) で、det(b - a, c - a, d - a) に等しい。
// 正なら d は a, b, c をこの順に見て反時計回りに見える側、つまり法線 (b - a) x (c - a) が向く側に
// ある。a, b, c が外から見て反時計回りの面なら、正が外側、0 が面上、負が内側になる。
template <class K> struct Point3D {
 K x, y, z;
 constexpr Point3D(K x= K(), K y= K(), K z= K()): x(x), y(y), z(z) {}
 constexpr Point3D& operator+=(const Point3D& p) { return x+= p.x, y+= p.y, z+= p.z, *this; }
 constexpr Point3D& operator-=(const Point3D& p) { return x-= p.x, y-= p.y, z-= p.z, *this; }
 constexpr Point3D& operator*=(K a) { return x*= a, y*= a, z*= a, *this; }
 constexpr Point3D& operator/=(K a) { return x/= a, y/= a, z/= a, *this; }
 constexpr Point3D operator+(const Point3D& p) const { return {x + p.x, y + p.y, z + p.z}; }
 constexpr Point3D operator-(const Point3D& p) const { return {x - p.x, y - p.y, z - p.z}; }
 constexpr Point3D operator*(K a) const { return {x * a, y * a, z * a}; }
 constexpr Point3D operator/(K a) const { return {x / a, y / a, z / a}; }
 friend constexpr Point3D operator*(K a, const Point3D& p) { return {a * p.x, a * p.y, a * p.z}; }
 constexpr Point3D operator-() const { return {-x, -y, -z}; }
 constexpr bool operator<(const Point3D& p) const { return x != p.x ? x < p.x : y != p.y ? y < p.y : z < p.z; }
 constexpr bool operator>(const Point3D& p) const { return p < *this; }
 constexpr bool operator<=(const Point3D& p) const { return !(p < *this); }
 constexpr bool operator>=(const Point3D& p) const { return !(*this < p); }
 constexpr bool operator==(const Point3D& p) const { return x == p.x && y == p.y && z == p.z; }
 constexpr bool operator!=(const Point3D& p) const { return x != p.x || y != p.y || z != p.z; }
 // in から x、y、z の順に >> で読む。Scanner と istream のどちらも In になれる。
 template <class In> requires(geo_internal::has_extract_v<In, K>) static Point3D read(In& in) {
  Point3D p;
  in >> p.x >> p.y >> p.z;
  return p;
 }
 // out に "x y z" の形で << で書く。ostream と Printer のどちらも Out になれる。
 template <class Out> requires(geo_internal::has_insert_v<Out, K>) void write(Out& out) const { out << x << ' ' << y << ' ' << z; }
 friend std::istream& operator>>(std::istream& is, Point3D& p) {
  p= read(is);
  return is;
 }
 friend std::ostream& operator<<(std::ostream& os, const Point3D& p) {
  p.write(os);
  return os;
 }
};
template <class K> constexpr wide_t<K> dot(const Point3D<K>& p, const Point3D<K>& q) {
 return wide_t<K>(p.x) * q.x + wide_t<K>(p.y) * q.y + wide_t<K>(p.z) * q.z;
}
// 外積 (p x q)。成分を wide_t<K> で計算し、3 次元のベクトルとして返す。
template <class K> constexpr Point3D<wide_t<K>> cross(const Point3D<K>& p, const Point3D<K>& q) {
 using W= wide_t<K>;
 return {W(p.y) * q.z - W(p.z) * q.y, W(p.z) * q.x - W(p.x) * q.z, W(p.x) * q.y - W(p.y) * q.x};
}
// det(b - a, c - a, d - a) = (b - a) . ((c - a) x (d - a))。符号の向きは冒頭のコメントを参照。
template <class K> constexpr wide_t<K> orient3d(const Point3D<K>& a, const Point3D<K>& b, const Point3D<K>& c, const Point3D<K>& d) {
 using W= wide_t<K>;
 const W abx= W(b.x) - a.x, aby= W(b.y) - a.y, abz= W(b.z) - a.z;
 const W acx= W(c.x) - a.x, acy= W(c.y) - a.y, acz= W(c.z) - a.z;
 const W adx= W(d.x) - a.x, ady= W(d.y) - a.y, adz= W(d.z) - a.z;
 return abx * (acy * adz - acz * ady) - aby * (acx * adz - acz * adx) + abz * (acx * ady - acy * adx);
}
