#pragma once
#include <algorithm>
#include <bit>
#include <type_traits>
#include "neo/base/core/geo/Polygon.hpp"
#include "neo/base/core/util/periodic_search.hpp"
#include "neo/base/core/util/radix_sort.hpp"
namespace geo_internal {
// 外積の符号を相対で判定するときの EPS (向きの差の sin)。浮動小数の丸め (倍精度で 1e-16 ほど) より大きく、
// 向きの差が 1e-8 ほどある向きは同じとみなさない大きさとして 1e-12 にする。
inline constexpr long double relative_eps= 1e-12L;
// 2 ベクトル a, b の外積の符号。浮動小数では |cross(a, b)| が relative_eps * |a| * |b| 以下のとき 0 とみなす
// (向きの差の sin が relative_eps 以下)。整数の型では sgn(cross(a, b)) と同じで exact。
template <class K> constexpr int cross_sgn(const Point<K>& a, const Point<K>& b) {
 if constexpr(std::is_floating_point_v<K>) {
  using W= wide_t<K>;
  const W cr= cross(a, b);
  if(cr == 0) return 0;
  const int s= cr > 0 ? 1 : -1;
  // 境の計算は double で行う (arm の long double は 128 ビットで遅い)。
  const double ax= a.x < 0 ? -(double)a.x : (double)a.x, ay= a.y < 0 ? -(double)a.y : (double)a.y;
  const double bx= b.x < 0 ? -(double)b.x : (double)b.x, by= b.y < 0 ? -(double)b.y : (double)b.y;
  const double ma= ax > ay ? ax : ay, mb= bx > by ? bx : by;
  constexpr double eps= (double)relative_eps;
  const double prod= ma * mb, cd= (double)cr;
  // |a| |b| <= 2 max(|a|) max(|b|) なので、|cross| がこの境を超えれば符号は決まる。
  if((cd < 0 ? -cd : cd) > (2 * eps) * prod) return s;
  const double na= (double)a.x * (double)a.x + (double)a.y * (double)a.y;
  const double nb= (double)b.x * (double)b.x + (double)b.y * (double)b.y;
  return cd * cd <= eps * eps * na * nb ? 0 : s;
 } else return sgn(cross(a, b));
}
// ps を辞書順 (x、同じなら y) に並べる。整数の座標で、x と y の値の幅の bit 数の和が 64 以下なら、2 つを 1 つの鍵に
// まとめて radix_sort で並べる (点 50 万個で std::sort の 7 倍ほど速い)。
template <class K> void sort_points(std::vector<Point<K>>& ps) {
 if constexpr(std::is_integral_v<K> && sizeof(K) <= 8) {
  if(ps.size() >= 256) {
   K x0= ps[0].x, x1= x0, y0= ps[0].y, y1= y0;
   for(const auto& p: ps) x0= std::min(x0, p.x), x1= std::max(x1, p.x), y0= std::min(y0, p.y), y1= std::max(y1, p.y);
   const auto u= [](K v) { return (unsigned long long)v; };
   const int yw= std::bit_width(u(y1) - u(y0));
   if(std::bit_width(u(x1) - u(x0)) + yw <= 64) {
    radix_sort(ps, [=](const Point<K>& p) { return yw < 64 ? (u(p.x) - u(x0)) << yw | (u(p.y) - u(y0)) : u(p.y) - u(y0); });
    return;
   }
  }
 }
 std::sort(ps.begin(), ps.end());
}
}
// 凸多角形。点の集合から凸包を作るか、空のまま作る。頂点は反時計回り。
// 面積が正のとき、頂点 0 は角 (一直線に並んだ頂点の並びの途中でない頂点) にする。コンストラクタ (辞書順の
// 最小の頂点から始まる) と cut (頂点 0 が残ればそこから始まる) と Affine (鏡映を含むときは、頂点 0 の
// 像を残したまま後ろの並びだけを逆にする) がこれを保つ。where は頂点 0 が角であることを使う。
template <class K> struct Convex: Polygon<K> {
 using P= Point<K>;
 Convex() {}
 Convex(std::vector<P> ps, bool strict= true) {
  geo_internal::sort_points(ps), ps.erase(std::unique(ps.begin(), ps.end()), ps.end());
  int n= ps.size(), k= 0;
  auto& ch= this->dat;
  if(n < 3) {
   ch= ps;
   return;
  }
  ch.resize(2 * n);
  for(int i= 0; i < n; ch[k++]= ps[i++])
   while(k > 1 && geo_internal::cross_sgn(ch[k - 1] - ch[k - 2], ps[i] - ch[k - 2]) < strict) --k;
  for(int i= n - 1, t= k; i--; ch[k++]= ps[i])
   while(k > t && geo_internal::cross_sgn(ch[k - 1] - ch[k - 2], ps[i] - ch[k - 2]) < strict) --k;
  ch.resize(k - 1), this->build();
 }
 std::pair<P, P> farthest_pair() const {
  auto& ch= this->dat;
  int n= ch.size(), i= 0, j= 0;
  if(n == 2) return {ch[0], ch[1]};
  if(n == 1) return {ch[0], ch[0]};
  for(int k= n; k--;) {
   if(ch[i] > ch[k]) i= k;
   if(ch[j] < ch[k]) j= k;
  }
  std::pair<P, P> ret{ch[i], ch[j]};
  auto mx= dist2(ch[i], ch[j]);
  for(int si= i, sj= j; i != sj || j != si;) {
   if(int ni= this->next(i), nj= this->next(j); sgn(cross(ch[ni] - ch[i], ch[nj] - ch[j])) < 0) i= ni;
   else j= nj;
   if(auto len= dist2(ch[i], ch[j]); mx < len) mx= len, ret= {ch[i], ch[j]};
  }
  return ret;
 }
 long double diameter() const {
  auto [p, q]= farthest_pair();
  return std::sqrt((long double)dist2(p, q));
 }
 // side > 0 なら直線の左側、side < 0 なら右側との共通部分。
 Convex cut(const Line<K>& l, int side= 1) const {
  Convex ret;
  for(const auto& e: this->edges()) {
   auto d= e.q - e.p;
   K a= cross(d, l.d), b= cross(l.p - e.p, l.d);
   int s= sgn(b);
   if(s * side >= 0) ret.dat.emplace_back(e.p);
   if(s && sgn(a))
    if(b/= a; 0 < sgn(b) && sgn(b - 1) < 0) ret.dat.emplace_back(e.p + b * d);
  }
  ret.build();
  return ret;
 }
 // { (x, y): 多角形の内で (ax + by + c) * side >= 0 }
 Convex cut(K a, K b, K c, int side= 1) const {
  int sa= sgn(a), sb= sgn(b), sc= sgn(c);
  if(!sa && !sb) return sc * side < 0 ? Convex() : *this;
  return cut(Line<K>(a, b, c), side);
 }
 // +1: 内, 0: 周上, -1: 外。Polygon::where と同じ約束で、頂点 0 から見た扇形の角を二分探索する。O(log n)。
 // 頂点は反時計回りで、面積が正なら一直線に並ぶ頂点を含んでいてもよい (頂点 0 は角)。n < 3 と
 // 面積 0 のときは Polygon::where (O(n)) に回す。
 [[gnu::always_inline]] int where(const P& p) const {
  auto& ch= this->dat;
  int n= (int)ch.size();
  if(n == 0) return -1;
  if(n < 3 || this->area2() == 0) return Polygon<K>::where(p);
  if(p == ch[0]) return 0;
  if(sgn(cross(ch[1] - ch[0], p - ch[0])) < 0 || sgn(cross(ch[n - 1] - ch[0], p - ch[0])) > 0) return -1;
  // v_{n-1} と同じ角のときがあるので、右端の番兵は n (角が必ず大きい)。
  int lo= 1, hi= n;
  while(hi - lo > 1) {
   int mid= (lo + hi) / 2;
   if(sgn(cross(ch[mid] - ch[0], p - ch[0])) >= 0) lo= mid;
   else hi= mid;
  }
  if(hi == n || sgn(cross(ch[lo] - ch[0], p - ch[0])) == 0) return where_on_ray(lo, p);
  // hi は sgn(cross(ch[hi] - ch[0], p - ch[0])) < 0 となる最初の番号なので、p は ch[0] から見て ch[hi] より時計回りにある。
  // すると cross(ch[0] - ch[hi], p - ch[hi]) = -cross(ch[hi] - ch[0], p - ch[0]) は正で、sgn を通しても +1 になる。
  // この判定 (元の d) は要らない。
  // 浮動小数の型では、境界の近くでこの 2 つの外積の丸めが食い違いうる。
  // そのような点の内外は、どちらの式でも決まらない。
  int b= sgn(cross(ch[hi] - ch[lo], p - ch[lo]));
  if(b < 0) return -1;
  return b == 0 ? 0 : 1;
 }
 // d との内積が最大の頂点の番号。(dot(v, d), dot(v, r)) を辞書式に比べる。r = (d.y, -d.x) は d を
 // 時計回りに 90 度回した向きで、d を r の側へわずかに傾けたのと同じ。相異なる頂点の値は相異なり、
 // 円環の上で狭義の単峰になる。同じ値の並び (辺が d と直交するときや strict = false の平らな所) の
 // うち、反時計回りで先頭の頂点が最大になる。d = 0 はすべて同じなので 0。
 // n == 0 は -1、n == 1 は 0。O(log n)。
 [[gnu::always_inline]] int extreme_vertex(const P& d) const {
  int n= (int)this->size();
  if(n == 0) return -1;
  if(!d.x && !d.y) return 0;
  auto& ch= this->dat;
  const P r{d.y, -d.x};
  auto less= [&](long long i, long long j) {
   auto di= dot(ch[i], d), dj= dot(ch[j], d);
   return di != dj ? di < dj : dot(ch[i], r) < dot(ch[j], r);
  };
  return (int)periodic_local_max_by(less, n);
 }
 // 外の点 p から引いた 2 本の接線の接点の番号の組 (小さい順)。p から見た向きが同じ (p と一直線の)
 // 頂点は、p から近いほうを小さいとする。最小の側では p に近い頂点、最大の側では p から遠い頂点が
 // 選ばれ、どちらも重なった辺の両端のうち反時計回りの並びで先頭の頂点になる。
 // p が内か周上のときと、n < 3 か面積 0 のときは {-1, -1}。O(log n)。
 [[gnu::always_inline]] std::pair<int, int> tangent(const P& p) const {
  int n= (int)this->size();
  if(n < 3 || this->area2() == 0 || this->where(p) != -1) return {-1, -1};
  auto a= [&](int i) { return this->dat[i] - p; };
  auto less= [&](long long i, long long j) {
   int s= sgn(cross(a(i), a(j)));
   return s ? s > 0 : norm2(a(i)) < norm2(a(j));
  };
  int s1= (int)periodic_local_min_by(less, n), s2= (int)periodic_local_max_by(less, n);
  if(s1 > s2) std::swap(s1, s2);
  return {s1, s2};
 }
 friend Affine<K>;
 private:
 // p が v0 から v_lo への射線上にあるとき (角が v_lo と同じとき) の判定。O(log n)。
 // 角が同じ頂点の並び [t, lo] が射線上の周をなす。凸多角形ではその並びは一直線に並ぶので、
 // その辺が覆う距離 [dmin, dmax] は両端の v_t と v_lo の 2 点で決まる。その上なら周上、
 // それより v0 に近ければ内、dmax より遠ければ外。t == 1 か lo == n-1 のときは v0 から
 // dmax までが周 (辺 (0, 1) か (n-1, 0) も射線上にある) になる。
 // 浮動小数の型では、sgn の EPS (絶対値 1e-9) が同じ角とみなす並びが一直線に並ぶとは限らず、
 // EPS が効くほど小さい座標や細い角で、Polygon::where と答えが食い違いうる。
 [[gnu::always_inline]] int where_on_ray(int lo, const P& p) const {
  auto& ch= this->dat;
  int n= (int)ch.size();
  auto dp= dot(p - ch[0], ch[lo] - ch[0]);
  if(sgn(dp) <= 0) return -1;  // p は v0 か、v0 より後ろ (v0 は先に返る)
  int l= 1, r= lo;
  while(l < r) {
   int mid= (l + r) / 2;
   if(sgn(cross(ch[mid] - ch[0], ch[lo] - ch[0])) == 0) r= mid;
   else l= mid + 1;
  }
  int t= l;
  auto pp= norm2(p - ch[0]);
  auto dt= norm2(ch[t] - ch[0]), dl= norm2(ch[lo] - ch[0]);
  auto dmax= dt < dl ? dl : dt, dmin= dt < dl ? dt : dl;
  if(pp > dmax) return -1;
  if(t == 1 || lo == n - 1) return 0;
  return dmin <= pp ? 0 : 1;
 }
};
template <class K> std::pair<Point<K>, Point<K>> farthest_pair(const std::vector<Point<K>>& ps) { return Convex<K>(ps).farthest_pair(); }
template <class K> Convex<K> Affine<K>::operator()(const Convex<K>& c) const {
 Convex<K> d;
 for(const auto& p: c) d.dat.emplace_back((*this)(p));
 // 鏡映 (行列式が負) のときも、前の頂点 0 の像 (角) を頂点 0 に残したまま反時計回りにする。
 // build() は面積が負のときに並びを丸ごと逆にするので、先に dat[1..n) だけを逆にしておく。
 if(a00 * a11 - a01 * a10 < 0 && d.dat.size() > 1) std::reverse(d.dat.begin() + 1, d.dat.end());
 d.build();
 return d;
}
