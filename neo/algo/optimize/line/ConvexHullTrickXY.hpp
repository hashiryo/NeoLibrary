#pragma once
#include <cassert>
#include <limits>
#include <set>
#include <utility>
// 点 (a, b) を足しながら、方向 (x, y) での a x + b y の最大と最小を引く凸包チャート。
// 点を足す順も、問う方向の順も問わない。足すのも問うのも O(log n)。
// 1 変数の x で引くときは LiChaoTree か MonotoneCHT を使う。こちらは問いが方向 (x, y) で、
// y で割った比 x / y の上では 2 本の直線の包絡を引くことになる。y = 0 の問いは傾きの最大と最小で答える。
// 傾きの順を問わない 1 変数の凸包チャート (今の Library の ConvexHullTrick) が要るだけなら、この中の
// UpperHull がそのまま使える。今は公開していない。
// T は 64 bit までの符号付き整数。a x + b y が T に収まり、交点の比較で掛ける差の積 (b の差と a の差、
// b の差と y、a の差と x) が __int128 に収まること。交点の位置は整数の比で厳密に持ち、比較は __int128 の積で行う。
// 点を 1 つも足さないうちの問いは未定義。最小は、点の符号を反転した最大で持つ。
namespace convex_hull_trick_xy_internal {
// 交点の位置。den > 0 で、den == 0 のときは num の符号の無限大。差が T を超えても正しく比べるため __int128 で持つ。
template <class T> struct Ratio {
 __int128 num, den;
};
template <class T> bool ratio_lt(const Ratio<T>& u, const Ratio<T>& v) {
 if(u.den == 0) return u.num < 0 && !(v.den == 0 && v.num < 0);
 if(v.den == 0) return v.num > 0;
 return u.num * v.den < v.num * u.den;
}
// 直線 y = a x + b。p は傾きの次の直線との交点 (次の直線がないときは +無限大)。
template <class T> struct Line {
 T a, b;
 mutable Ratio<T> p;
 bool operator<(const Line& o) const { return a < o.a; }
};
// 直線を傾きの順を問わずに足しながら、点 x での最大を引く (上側の包絡)。
template <class T> class UpperHull {
 using R= Ratio<T>;
 struct Cmp {
  using is_transparent= void;
  bool operator()(const Line<T>& x, const Line<T>& y) const { return x < y; }
  bool operator()(const Line<T>& x, const R& k) const { return ratio_lt(x.p, k); }
  bool operator()(const R& k, const Line<T>& x) const { return ratio_lt(k, x.p); }
 };
 using It= typename std::multiset<Line<T>, Cmp>::iterator;
 std::multiset<Line<T>, Cmp> ls_;
 // x と y の交点を x->p に入れ、x が包絡に要らない (x->p が次の p 以上) なら true。
 bool fix(It x, It y) {
  if(y == ls_.end()) {
   x->p= R{1, 0};
   return false;
  }
  if(x->a == y->a) x->p= x->b > y->b ? R{1, 0} : R{-1, 0};
  else x->p= R{(__int128)x->b - y->b, (__int128)y->a - x->a};
  return !ratio_lt(x->p, y->p);
 }
public:
 void add_line(T a, T b) {
  auto z= ls_.insert(Line{a, b, R{0, 1}}), y= z++, x= y;
  while(fix(y, z)) z= ls_.erase(z);
  if(x != ls_.begin()) {
   --x;
   if(fix(x, y)) {
    y= ls_.erase(y);
    fix(x, y);
   }
  }
  while(true) {
   y= x;
   if(y == ls_.begin()) break;
   --x;
   if(ratio_lt(x->p, y->p)) break;
   fix(x, ls_.erase(y));
  }
 }
 bool empty() const { return ls_.empty(); }
 // 比 num / den (den > 0) で最大になる直線。
 [[gnu::always_inline]] std::pair<T, T> line_at(T num, T den) const {
  assert(!empty());
  auto it= ls_.lower_bound(R{num, den});
  return {it->a, it->b};
 }
};
}  // namespace convex_hull_trick_xy_internal
template <class T= long long> class ConvexHullTrickXY {
 convex_hull_trick_xy_internal::UpperHull<T> mx_, mn_;  // mn_ には (-a, -b) を入れる
 T amin_= std::numeric_limits<T>::max(), amax_= std::numeric_limits<T>::lowest();
public:
 // 点 (a, b) を足す。a と b は、符号を反転しても T に収まること。
 void insert(T a, T b) {
  mx_.add_line(a, b), mn_.add_line(-a, -b);
  if(a < amin_) amin_= a;
  if(a > amax_) amax_= a;
 }
 bool empty() const { return mx_.empty(); }
 // a x + b y の最大。y が負のときは、比 x / y で最小になる点を引く。
 [[gnu::always_inline]] T get_max(T x, T y) const {
  assert(!empty());
  if(y == 0) return x > 0 ? amax_ * x : amin_ * x;
  if(y > 0) {
   auto [a, b]= mx_.line_at(x, y);
   return T((__int128)a * x + (__int128)b * y);
  }
  auto [a, b]= mn_.line_at(-x, -y);
  return T(-((__int128)a * x + (__int128)b * y));
 }
 // a x + b y の最小。y が負のときは、比 x / y で最大になる点を引く。
 [[gnu::always_inline]] T get_min(T x, T y) const {
  assert(!empty());
  if(y == 0) return x > 0 ? amin_ * x : amax_ * x;
  if(y > 0) {
   auto [a, b]= mn_.line_at(x, y);
   return T(-((__int128)a * x + (__int128)b * y));
  }
  auto [a, b]= mx_.line_at(-x, -y);
  return T((__int128)a * x + (__int128)b * y);
 }
};
