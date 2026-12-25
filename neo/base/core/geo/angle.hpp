#pragma once
#include <algorithm>
#include <cmath>
#include <numbers>
#include <type_traits>
#include <vector>
#include "neo/base/core/geo/Point.hpp"
#include "neo/base/core/util/radix_sort.hpp"
// 角度の変換と回転、偏角の比較と並べ替え。AngleComp は整数の座標で exact に偏角を比べる (-pi, pi] の順。
inline long double radian_to_degree(long double r) { return r * 180.0 / std::numbers::pi_v<long double>; }
inline long double degree_to_radian(long double d) { return d * std::numbers::pi_v<long double> / 180.0; }
inline long double normalize_radian(long double r) {
 constexpr long double pi= std::numbers::pi_v<long double>;
 return r= std::fmod(r + pi, 2 * pi), r > 0 ? r - pi : r + pi;
}
template <class K> long double angle(const Point<K>& p) { return std::atan2((long double)p.y, (long double)p.x); }
template <class K> long double angle(const Point<K>& p, const Point<K>& q) { return std::atan2((long double)cross(p, q), (long double)dot(p, q)); }
template <class K> Affine<K> rotate(long double theta) {
 long double c= std::cos(theta), s= std::sin(theta);
 return {K(c), K(-s), K(s), K(c), Point<K>{0, 0}};
}
template <class K> Affine<K> rotate(const Point<K>& p, long double theta) {
 long double c= std::cos(theta), s= std::sin(theta);
 return {K(c), K(-s), K(s), K(c), Point<K>{K(p.x - c * p.x + s * p.y), K(p.y - s * p.x - c * p.y)}};
}
template <class K> Affine<K> rotate90(const Point<K>& p) { return {0, -1, 1, 0, p - !p}; }
template <class K> class AngleComp {
 using P= Point<K>;
 static int quad(const P& p) {
  if(int s= sgn(p.y); s) return s;
  return sgn(p.x) < 0 ? 2 : 0;
 }
public:
 bool operator()(const P& p, const P& q) const {
  if(int a= quad(p), b= quad(q); a != b) return a < b;
  // 差の符号でなく 2 つの積を比べる。差で書くと、浮動小数では積和の命令にまとめられて、同じ向きどうしでも真になることがある。
  return wide_t<K>(p.x) * q.y > wide_t<K>(p.y) * q.x;
 }
};
// ps を AngleComp の順 (偏角 (-pi, pi]、原点は偏角 0) に並べる。同じ向きの点どうしの順は決めない。整数の座標で絶対値が
// 2^51 以下の大きい列は、偏角の順を崩さない 31 bit の値を鍵に radix_sort してから、鍵が同じ区間だけを AngleComp で
// 並べる (点 20 万個で std::sort の 5 倍ほど速い)。結果は std::sort(ps, AngleComp) と同じ並びになる (同じ向きの点の
// 順を除く)。
template <class K> void sort_by_angle(std::vector<Point<K>>& ps) {
 if constexpr(std::is_integral_v<K> && sizeof(K) <= 8) {
  constexpr long long LIM= 1ll << 51;
  bool fits= ps.size() >= 256;
  if(fits)
   for(const auto& p: ps) {
    if constexpr(std::is_signed_v<K>) fits&= -LIM <= (long long)p.x && (long long)p.x <= LIM && -LIM <= (long long)p.y && (long long)p.y <= LIM;
    else fits&= (unsigned long long)p.x <= (unsigned long long)LIM && (unsigned long long)p.y <= (unsigned long long)LIM;
   }
  if(fits) {
   struct E {
    unsigned key;
    Point<K> p;
   };
   std::vector<E> a;
   a.reserve(ps.size());
   for(const auto& p: ps) {
    // 下半分 (y < 0) は (x + s) / s (0 より大きく 2 より小さい)、偏角 0 は 2、上半分は 2 + (s - x) / s、偏角 pi は 4。
    // s = |x| + |y| との差と和は double で exact なので、割り算の丸めは順を崩さない。
    const long long x= (long long)p.x, y= (long long)p.y, t= (x < 0 ? -x : x) + (y < 0 ? -y : y);
    double v;
    if(y < 0) v= double(x + t) / double(t);
    else if(y > 0) v= 2 + double(t - x) / double(t);
    else v= x < 0 ? 4 : 2;
    a.push_back({unsigned(v * 0x1p29), p});
   }
   radix_sort(a, [](const E& e) { return e.key; });
   const int n= (int)a.size();
   for(int i= 0; i < n; ++i) ps[i]= a[i].p;
   for(int l= 0, r= 1; r <= n; ++r)
    if(r == n || a[r].key != a[l].key) {
     if(r - l > 1) std::sort(ps.begin() + l, ps.begin() + r, AngleComp<K>());
     l= r;
    }
   return;
  }
 }
 std::sort(ps.begin(), ps.end(), AngleComp<K>());
}
