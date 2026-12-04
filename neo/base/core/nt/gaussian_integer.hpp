#pragma once
#include <type_traits>
// ガウス整数 Z[i] = { a + b i | a, b は整数 } の型と、その最大公約数。
//   GaussianInteger<Int> x(a, b);  // a + b i
//   x + y、x - y、x * y、-x、x == y、x.norm() (a^2 + b^2)
//   gcd(x, y);                     // 最大公約数 (単位 ±1、±i 倍の不定性がある)
//
// gcd は Stein の方法 (2 進 gcd) の Z[i] 版で、割り算を使わない。a + b i が 1 + i で割り切れるのは a と b の偶奇が
// 同じときで、商は ((a + b) / 2) + ((b - a) / 2) i になる。両方から 1 + i を割れるだけ割って奇数にし、ノルムの
// 大きいほうから小さいほうの単位倍を引く。x と y がどちらも奇数 (2 で割れない) なら、差は必ず 1 + i で割れる
// ので、引いたあとに 1 + i を割れるだけ割る。これを繰り返すとノルムが減って止まる。共通に持っていた 1 + i は
// 最後に掛け戻す。
// 引くときは、4 つの単位 (±1、±i) のうち差のノルムが最小になるものを選ぶ。単位を掛けないと、x = 1、
// y = i のようにノルムが等しいときに差のノルムが増えて回り続ける。|x| ≥ |y| なら、4 つの候補が円周を 90 度
// ずつ分けるので、最小のノルムは |x| より小さい。最小の単位は、Re(x conj(y)) と Im(x conj(y)) の絶対値の
// 大きいほうの符号で決まる。
// ノルムは Int で計算するので、|a| と |b| が 3 × 10^9 未満なら long long に収まる。
template <class Int> struct GaussianInteger {
 static_assert(std::is_signed_v<Int>, "GaussianInteger は符号つきの整数の型で使う");
 using T= Int;
 T a= T(), b= T();
 constexpr GaussianInteger()= default;
 constexpr GaussianInteger(T a_, T b_): a(a_), b(b_) {}
 [[gnu::always_inline]] constexpr GaussianInteger operator+() const { return *this; }
 [[gnu::always_inline]] constexpr GaussianInteger operator-() const { return {-a, -b}; }
 [[gnu::always_inline]] constexpr GaussianInteger operator+(const GaussianInteger& r) const { return {a + r.a, b + r.b}; }
 [[gnu::always_inline]] constexpr GaussianInteger operator-(const GaussianInteger& r) const { return {a - r.a, b - r.b}; }
 // (a + b i)(c + d i) = (a c - b d) + (a d + b c) i
 [[gnu::always_inline]] constexpr GaussianInteger operator*(const GaussianInteger& r) const { return {a * r.a - b * r.b, a * r.b + b * r.a}; }
 [[gnu::always_inline]] constexpr GaussianInteger& operator+=(const GaussianInteger& r) { return a+= r.a, b+= r.b, *this; }
 [[gnu::always_inline]] constexpr GaussianInteger& operator-=(const GaussianInteger& r) { return a-= r.a, b-= r.b, *this; }
 [[gnu::always_inline]] constexpr GaussianInteger& operator*=(const GaussianInteger& r) { return *this= *this * r; }
 [[gnu::always_inline]] constexpr bool operator==(const GaussianInteger& r) const { return a == r.a && b == r.b; }
 [[gnu::always_inline]] constexpr bool operator!=(const GaussianInteger& r) const { return !(*this == r); }
 // |a + b i|^2 = a^2 + b^2
 [[gnu::always_inline]] constexpr T norm() const { return a * a + b * b; }
 [[gnu::always_inline]] constexpr bool is_zero() const { return (a | b) == 0; }
 // 1 + i で割り切れるか (a と b の偶奇が同じか)。
 [[gnu::always_inline]] constexpr bool div_1pi_ok() const { return ((a ^ b) & 1) == 0; }
 // 1 + i で割った商。割り切れるときにだけ使う (a + b と b - a が偶数なので、算術シフトで正確)。
 [[gnu::always_inline]] constexpr GaussianInteger div_1pi() const { return {(a + b) >> 1, (b - a) >> 1}; }
 [[gnu::always_inline]] constexpr GaussianInteger mul_1pi() const { return {a - b, a + b}; }
 // x から y の単位倍 (y、-y、i y、-i y) を引いて、差のノルムが最小になるものを返す。
 // |x - u y|^2 = |x|^2 + |y|^2 - 2 Re(x conj(u y)) なので、Re(x conj(u y)) が最大の u を選べばよい。
 // t = x conj(y) とすると、u = 1 で Re = t.a、u = i で Re = t.b、u = -1 と -i はその符号違いになる。
 [[gnu::always_inline]] static constexpr GaussianInteger sub_best_unit(const GaussianInteger& x, const GaussianInteger& y) {
  const T ta= x.a * y.a + x.b * y.b;  // Re(x conj(y))
  const T tb= x.b * y.a - x.a * y.b;  // Im(x conj(y))
  const T aa= ta < 0 ? -ta : ta, ab= tb < 0 ? -tb : tb;
  const GaussianInteger u= aa >= ab ? (ta >= 0 ? y : -y) : (tb >= 0 ? GaussianInteger{-y.b, y.a} : GaussianInteger{y.b, -y.a});
  return {x.a - u.a, x.b - u.b};
 }
};
// x と y の最大公約数。0 との gcd は 0 でないほう、両方 0 なら 0。単位 ±1、±i 倍の不定性がある。
template <class Int> [[gnu::always_inline]] GaussianInteger<Int> gcd(const GaussianInteger<Int>& x, const GaussianInteger<Int>& y) {
 using G= GaussianInteger<Int>;
 if(x.is_zero()) return y;
 if(y.is_zero()) return x;
 G p= x, q= y;
 int kp= 0, kq= 0;
 while(p.div_1pi_ok()) p= p.div_1pi(), ++kp;
 while(q.div_1pi_ok()) q= q.div_1pi(), ++kq;
 const int k= kp < kq ? kp : kq;
 if(p.norm() < q.norm()) {
  const G t= p;
  p= q, q= t;
 }
 while(!q.is_zero()) {
  p= G::sub_best_unit(p, q);
  if(p.is_zero()) {
   p= q;
   break;
  }
  while(p.div_1pi_ok()) p= p.div_1pi();
  if(p.norm() < q.norm()) {
   const G t= p;
   p= q, q= t;
  }
 }
 for(int i= 0; i < k; ++i) p= p.mul_1pi();
 return p;
}
