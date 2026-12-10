#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <limits>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>
// 区分線形な凸関数 f を 2 本のヒープで持つ軽い版。折れ点を (座標, 重み) の組にして、
// 最小を取る区間の左の折れ点を最大ヒープ L に、右の折れ点を最小ヒープ R に置く。
// L と R はそれぞれ x に足す遅延を 1 つ持つ。最小値は変数に持つ。
// f(x) = C + lin*x + sum_{p in L} w (p-x)_+ + sum_{q in R} w (x-q)_+
// L の最大を maxL、R の最小を minR とすると、lin = 0 のとき最小を取る区間は [maxL, minR]。
// 主な操作: add_const、add_linear、add_abs (a|x-x0|)、add_ramp (max(0, a(x-x0)))、
// add_max (max(a(x-x0), b(x-x0)))、add_inf (定義域の制限。重みの大きい壁で表す)、
// shift (f(x) <- f(x-x0))、chmin_cum (f(x) <- min_{y<=x} f(y)、引数 true で min_{x<=y})、
// chmin_slide_win (f(x) <- min_{lb<=y<=ub} f(x-y))、min、argmin、f(x)、operator+= (和)。
// PiecewiseLinearConvex と同じ意味だが、定義域の制限は重み WALL の折れ点 (壁) で表す。
// 壁は定義域の外でしか値に効かないので、定義域の中では PiecewiseLinearConvex と同じ関数になる。
// 壁が効く条件: 壁以外の折れ点の重みの和 (add_abs、add_ramp、add_max の a の和と、
// add_linear で壁から移った分) が WALL 未満であること。詳しくは md を読むこと。
// T は 32 bit か 64 bit の符号付き整数 (計算は 64 bit か 128 bit で行う)。
template <class T= long long> class SlopeTrick {
 static_assert(std::is_integral_v<T> && std::is_signed_v<T> && sizeof(T) <= 8, "T must be a 32-bit or 64-bit signed integer");
 using D= std::conditional_t<(sizeof(T) < 8), long long, __int128_t>;
 // 壁の重み。定義域の外へ出る坂をこの重みで立てる。
 static constexpr T WALL= T(1) << (sizeof(T) * 8 - 2);
 struct Point {
  T x, w;
 };
 struct MaxCmp {  // L は最大ヒープ (x の大きい方が先頭)
  bool operator()(const Point& a, const Point& b) const { return a.x < b.x; }
 };
 struct MinCmp {  // R は最小ヒープ (x の小さい方が先頭)
  bool operator()(const Point& a, const Point& b) const { return a.x > b.x; }
 };
 std::vector<Point> l_, r_;
 D c_= 0;
 T lin_= 0;
 T lz_[2]= {0, 0};
 bool hb_[2]= {false, false};
 T bd_[2]= {0, 0};
 T lx(const Point& p) const { return p.x + lz_[0]; }
 T rx(const Point& p) const { return p.x + lz_[1]; }
 void push_l(T x, T w) {
  if(w <= 0) return;
  l_.push_back({T(x - lz_[0]), w}), std::push_heap(l_.begin(), l_.end(), MaxCmp{});
 }
 void push_r(T x, T w) {
  if(w <= 0) return;
  r_.push_back({T(x - lz_[1]), w}), std::push_heap(r_.begin(), r_.end(), MinCmp{});
 }
 void pop_l() { std::pop_heap(l_.begin(), l_.end(), MaxCmp{}), l_.pop_back(); }
 void pop_r() { std::pop_heap(r_.begin(), r_.end(), MinCmp{}), r_.pop_back(); }
 // 先頭の折れ点を、同じ座標の折れ点をまとめてから返す。和が T の範囲を超えるときはまとめない。
 Point pop_l_m() {
  Point p= l_.front();
  pop_l();
  for(; !l_.empty() && lx(l_.front()) == lx(p) && p.w <= std::numeric_limits<T>::max() - l_.front().w; pop_l()) p.w= T(p.w + l_.front().w);
  return p;
 }
 Point pop_r_m() {
  Point p= r_.front();
  pop_r();
  for(; !r_.empty() && rx(r_.front()) == rx(p) && p.w <= std::numeric_limits<T>::max() - r_.front().w; pop_r()) p.w= T(p.w + r_.front().w);
  return p;
 }
 // maxL > minR の間、両方の先頭から同じ重みずつ入れ替える。関数は変えずに C だけ直す。
 void fix() {
  while(!l_.empty() && !r_.empty()) {
   T ax= lx(l_.front()), bx= rx(r_.front());
   if(ax <= bx) break;
   auto a= pop_l_m();
   auto b= pop_r_m();
   T w= std::min(a.w, b.w);
   c_+= D(w) * (D(ax) - D(bx));
   push_l(ax, T(a.w - w)), push_r(bx, T(b.w - w));
   push_r(ax, w), push_l(bx, w);
  }
 }
 // lin_ を折れ点へ移す。移しきれずに定義域の端があるときは、その端で打ち切って C を直す。
 void normalize() {
  while(lin_ > 0 && !l_.empty()) {
   auto a= pop_l_m();
   T ax= lx(a), w= std::min(lin_, a.w);
   push_l(ax, T(a.w - w)), push_r(ax, w);
   c_+= D(w) * D(ax), lin_-= w;
  }
  while(lin_ < 0 && !r_.empty()) {
   D need= -(D)lin_;
   auto b= pop_r_m();
   T bx= rx(b), w= D(b.w) <= need ? b.w : T(need);
   push_r(bx, T(b.w - w)), push_l(bx, w);
   c_-= D(w) * D(bx), lin_+= w;
  }
  if(lin_ > 0 && hb_[0]) {  // L は空。定義域の左端で打ち切る
   T w= 0;
   while(!r_.empty() && rx(r_.front()) < bd_[0]) {
    auto b= pop_r_m();
    w+= b.w, c_+= D(b.w) * (D(bd_[0]) - D(rx(b)));
   }
   push_r(bd_[0], w), push_r(bd_[0], lin_);
   c_+= D(lin_) * D(bd_[0]), lin_= 0;
  } else if(lin_ < 0 && hb_[1]) {  // R は空。定義域の右端で打ち切る
   T w= 0;
   while(!l_.empty() && bd_[1] < lx(l_.front())) {
    auto a= pop_l_m();
    w+= a.w, c_+= D(a.w) * (D(lx(a)) - D(bd_[1]));
   }
   push_l(bd_[1], w), push_l(bd_[1], T(-(D)lin_));
   c_+= D(lin_) * D(bd_[1]), lin_= 0;
  }
 }
public:
 // f(x) := 0
 SlopeTrick() {}
 // f(x) += c
 void add_const(D c) { c_+= c; }
 // f(x) += a x。折れ点を重み |a| だけ反対のヒープへ移す。重みが足りなければ lin_ に残す。
 void add_linear(T a) {
  if(a == 0) return;
  if(a > 0) {
   while(a > 0 && !l_.empty()) {
    auto p= pop_l_m();
    T px= lx(p), w= std::min(a, p.w);
    push_l(px, T(p.w - w)), push_r(px, w);
    c_+= D(w) * D(px), a-= w;
   }
   if(a > 0) lin_+= a;
  } else {
   D need= -(D)a;
   while(need > 0 && !r_.empty()) {
    auto q= pop_r_m();
    T qx= rx(q), w= D(q.w) <= need ? q.w : T(need);
    push_r(qx, T(q.w - w)), push_l(qx, w);
    c_-= D(w) * D(qx), need-= w;
   }
   if(need > 0) lin_+= T(-need);
  }
  normalize();
 }
 // f(x) += a|x-x0| (a >= 0)
 void add_abs(T a, T x0) {
  if(assert(a >= 0); a <= 0) return;
  add_max(T(-a), a, x0);
 }
 // f(x) += max(0, a(x-x0))
 void add_ramp(T a, T x0) {
  if(a > 0) add_max(0, a, x0);
  else if(a < 0) add_max(a, 0, x0);
 }
 // f(x) += max(a(x-x0), b(x-x0)) (a < b)
 // x0 が定義域の外にあるときは、定義域の中で max は片方の傾きだけになるので折れ点を足さない
 // (PiecewiseLinearConvex と同じ)。
 void add_max(T a, T b, T x0) {
  assert(a < b);
  if(hb_[0] && !(bd_[0] < x0)) return c_-= D(b) * D(x0), lin_+= b, normalize();
  if(hb_[1] && !(x0 < bd_[1])) return c_-= D(a) * D(x0), lin_+= a, normalize();
  add_linear(a), c_-= D(a) * D(x0), push_r(x0, T(b - a)), fix(), normalize();
 }
 // right=false: x < x0 で f(x) = +inf、right=true: x0 < x で +inf。壁 (重み WALL の折れ点) で表す。
 void add_inf(bool right= false, T x0= 0) {
  if(!right) {
   if(hb_[0] && !(bd_[0] < x0)) return;
   assert(!hb_[1] || !(bd_[1] < x0)), hb_[0]= true, bd_[0]= x0, push_l(x0, WALL);
  } else {
   if(hb_[1] && !(x0 < bd_[1])) return;
   assert(!hb_[0] || !(x0 < bd_[0])), hb_[1]= true, bd_[1]= x0, push_r(x0, WALL);
  }
  fix(), normalize();
 }
 // f(x) <- f(x-x0)
 void shift(T x0) { lz_[0]+= x0, lz_[1]+= x0, bd_[0]+= x0, bd_[1]+= x0, c_-= D(lin_) * D(x0); }
 // rev=false: f(x) <- min_{y<=x} f(y)、rev=true: f(x) <- min_{x<=y} f(y)
 void chmin_cum(bool rev= false) {
  normalize();
  if(lin_ > 0) assert(rev);  // 下に有界でない (PiecewiseLinearConvex も assert する)
  else if(lin_ < 0) assert(!rev);
  else if(rev) l_.clear(), lz_[0]= 0;
  else r_.clear(), lz_[1]= 0;
  hb_[!rev]= false;
 }
 // f(x) <- min_{lb<=y<=ub} f(x-y)。(lb <= ub)
 void chmin_slide_win(T lb, T ub) {
  assert(lb <= ub), normalize();
  if(lin_ > 0) c_-= D(lin_) * D(ub);
  else if(lin_ < 0) c_-= D(lin_) * D(lb);
  lz_[0]+= lb, lz_[1]+= ub, bd_[0]+= lb, bd_[1]+= ub;
 }
 // f(x)。定義域の外は nullopt
 std::optional<D> operator()(T x) const {
  if(hb_[0] && x < bd_[0]) return std::nullopt;
  if(hb_[1] && bd_[1] < x) return std::nullopt;
  D ret= c_ + D(lin_) * D(x);
  for(auto& p: l_)
   if(T px= lx(p); x < px) ret+= D(p.w) * (D(px) - D(x));
  for(auto& q: r_)
   if(T qx= rx(q); qx < x) ret+= D(q.w) * (D(x) - D(qx));
  return ret;
 }
 // 最小値。下に有界でなければ nullopt
 std::optional<D> min() const {
  if(lin_ != 0) return std::nullopt;
  return c_;
 }
 // 最小を取る x の区間 [l, r]。区間が端の無い側へ伸びるときと、解が無いときは {1, 0}
 // 定義域の全体で平らなときは、PiecewiseLinearConvex と同じく {bd_[0], bd_[1]} を返す。
 std::array<T, 2> argmin() const {
  if(lin_ != 0) return {1, 0};
  bool le= l_.empty(), re= r_.empty();
  if(le && re) return {bd_[0], bd_[1]};  // 定数関数。PiecewiseLinearConvex と同じ答え
  if(hb_[0] || hb_[1]) {  // 定義域の全体で平ら (壁だけ) か調べる
   bool flat= (!hb_[0] && le) || (hb_[0] && (le || lx(l_.front()) <= bd_[0]));
   for(auto& p: l_)
    if(flat && !(lx(p) <= bd_[0])) { flat= false; break; }
   if(flat) {
    flat= (!hb_[1] && re) || (hb_[1] && (re || bd_[1] <= rx(r_.front())));
    for(auto& q: r_)
     if(flat && !(bd_[1] <= rx(q))) { flat= false; break; }
   }
   if(flat) return {bd_[0], bd_[1]};
  }
  if(le && !hb_[0]) return {1, 0};
  if(re && !hb_[1]) return {1, 0};
  T lo= le ? bd_[0] : lx(l_.front()), hi= re ? bd_[1] : rx(r_.front());
  if(hb_[0] && lo < bd_[0]) lo= bd_[0];
  if(hb_[1] && bd_[1] < hi) hi= bd_[1];
  return {lo, hi};
 }
 // f += g。g は値で受け、小さい方のヒープを大きい方へ 1 つずつ押し込む (破壊的)。
 void operator+=(SlopeTrick g) {
  bool nb[2]= {hb_[0], hb_[1]};
  T nbd[2]= {bd_[0], bd_[1]};
  if(g.hb_[0] && (!nb[0] || nbd[0] < g.bd_[0])) nb[0]= true, nbd[0]= g.bd_[0];
  if(g.hb_[1] && (!nb[1] || g.bd_[1] < nbd[1])) nb[1]= true, nbd[1]= g.bd_[1];
  if(assert(!nb[0] || !nb[1] || !(nbd[1] < nbd[0])); l_.size() + r_.size() < g.l_.size() + g.r_.size()) std::swap(*this, g);
  for(auto& p: g.l_) push_l(g.lx(p), p.w);
  for(auto& q: g.r_) push_r(g.rx(q), q.w);
  c_+= g.c_, lin_+= g.lin_, hb_[0]= nb[0], hb_[1]= nb[1], bd_[0]= nbd[0], bd_[1]= nbd[1], fix(), normalize();
 }
};
