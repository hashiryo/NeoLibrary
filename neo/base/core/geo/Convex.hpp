#pragma once
#include "neo/base/core/geo/Polygon.hpp"
#include "neo/base/core/util/periodic_search.hpp"
#include "neo/base/core/util/sort_unique.hpp"
// 凸多角形。点の集合から凸包を作るか、空のまま作る。頂点は反時計回り。
template <class K> struct Convex: Polygon<K> {
 using P= Point<K>;
 Convex() {}
 Convex(std::vector<P> ps, bool strict= true) {
  sort_unique(ps);
  int n= ps.size(), k= 0;
  auto& ch= this->dat;
  if(n < 3) {
   ch= ps;
   return;
  }
  ch.resize(2 * n);
  for(int i= 0; i < n; ch[k++]= ps[i++])
   while(k > 1 && sgn(cross(ch[k - 1] - ch[k - 2], ps[i] - ch[k - 2])) < strict) --k;
  for(int i= n - 1, t= k; i--; ch[k++]= ps[i])
   while(k > t && sgn(cross(ch[k - 1] - ch[k - 2], ps[i] - ch[k - 2])) < strict) --k;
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
 // +1: 内, 0: 周上, -1: 外。Polygon::where と同じ約束で、頂点 0 から見た扇形の角を二分探索する。
 // 頂点は反時計回りで、面積が正なら一直線に並ぶ頂点を含んでいてもよい。n < 3 と面積 0 のときは
 // Polygon::where (O(n)) に回す。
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
  int b= sgn(cross(ch[hi] - ch[lo], p - ch[lo])), d= sgn(cross(ch[0] - ch[hi], p - ch[hi]));
  if(b < 0 || d < 0) return -1;
  if(b == 0 || (d == 0 && hi == n - 1)) return 0;
  return 1;
 }
 // d との内積が最大の頂点の番号。同じ値の頂点が続くとき (辺が d と直交するときや、strict = false で
 // 辺の上に頂点があるとき) は、反時計回りの並びで先頭の頂点を返す。d = 0 はすべて同じなので 0。
 // n == 0 は -1、n == 1 は 0。O(log n)。
 [[gnu::always_inline]] int extreme_vertex(const P& d) const {
  int n= (int)this->size();
  if(n == 0) return -1;
  if(!d.x && !d.y) return 0;
  auto less= [&](long long i, long long j) { return dot(this->dat[i], d) < dot(this->dat[j], d); };
  int k= (int)periodic_local_max_by(less, n);
  int s= run_start(k, n, [&](int i, int j) { return !less(i, j) && !less(j, i); });
  return s < 0 ? 0 : s;
 }
 // 外の点 p から引いた 2 本の接線の接点の番号の組 (小さい順)。接線が辺に重なるとき (p が辺の
 // 延長線上にあるとき) は、重なった辺の両端のうち反時計回りの並びで先頭の頂点を選ぶ。
 // p が内か周上のときと、n < 3 か面積 0 のときは {-1, -1}。O(log n)。
 [[gnu::always_inline]] std::pair<int, int> tangent(const P& p) const {
  int n= (int)this->size();
  if(n < 3 || this->area2() == 0 || this->where(p) != -1) return {-1, -1};
  auto a= [&](int i) { return this->dat[i] - p; };
  auto less= [&](long long i, long long j) { return sgn(cross(a(i), a(j))) > 0; };
  auto eq= [&](int i, int j) { return sgn(cross(a(i), a(j))) == 0; };
  int s1= run_start((int)periodic_local_min_by(less, n), n, eq);
  int s2= run_start((int)periodic_local_max_by(less, n), n, eq);
  if(s1 > s2) std::swap(s1, s2);
  return {s1, s2};
 }
 friend Affine<K>;
 private:
 // p が v0 から v_lo への射線上にあるとき (角が v_lo と同じとき) の判定。
 // 角が同じ頂点の並び [t, lo] が射線上の周をなす。その辺が覆う距離 [dmin, dmax] の上なら周上、
 // それより v0 に近ければ内、dmax より遠ければ外。t == 1 か lo == n-1 のときは v0 から
 // dmax までが周 (辺 (0, 1) か (n-1, 0) も射線上にある) になる。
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
  auto dmax= norm2(ch[t] - ch[0]), dmin= dmax;
  for(int i= t + 1; i <= lo; ++i) {
   auto di= norm2(ch[i] - ch[0]);
   if(dmax < di) dmax= di;
   if(di < dmin) dmin= di;
  }
  if(pp > dmax) return -1;
  if(t == 1 || lo == n - 1) return 0;
  return dmin <= pp ? 0 : 1;
 }
 // k と同じ値が続く並び (周期 n の反時計回りの並び) の先頭の番号。eq(i, j) は i と j の値が同じか。
 // 前の頂点が違えば k が先頭。後ろの頂点が違えば、前へたどる述語が単調になるので二分探索する。
 // 両隣が同じとき (strict = false の平らな所の内側のときだけ起きる) は前へ 1 つずつたどる。
 // 並びが全部同じなら -1。
 template <class Eq> [[gnu::always_inline]] static int run_start(int k, int n, const Eq& eq) {
  if(!eq((k + n - 1) % n, k)) return k;
  if(!eq((k + 1) % n, k)) {
   int lo= 1, hi= n;
   while(hi - lo > 1) {
    int mid= (lo + hi) / 2;
    if(eq((k - mid + n) % n, k)) lo= mid;
    else hi= mid;
   }
   return (k - lo + n) % n;
  }
  for(int s= k;;) {
   s= (s + n - 1) % n;
   if(!eq(s, k)) return (s + 1) % n;
   if(s == k) return -1;
  }
 }
};
template <class K> std::pair<Point<K>, Point<K>> farthest_pair(const std::vector<Point<K>>& ps) { return Convex<K>(ps).farthest_pair(); }
template <class K> Convex<K> Affine<K>::operator()(const Convex<K>& c) const {
 Convex<K> d;
 for(const auto& p: c) d.dat.emplace_back((*this)(p));
 d.build();
 return d;
}
