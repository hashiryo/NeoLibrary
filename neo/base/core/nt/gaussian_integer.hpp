#pragma once
#include <type_traits>
// ガウス整数 Z[i] = { a + b i | a, b は整数 } の型と、その最大公約数。
//   GaussianInteger<Int> x(a, b);  // a + b i
//   x + y、x - y、x * y、-x、x == y、x.norm() (a^2 + b^2)
//   gcd(x, y);                     // 最大公約数 (単位 ±1、±i 倍の不定性がある)
//
// gcd は Z[i] の Euclid の互除法で、商は x / y = x conj(y) / |y|^2 の実部と虚部をそれぞれ最も近い整数に丸める。
// 余りのノルムは割る数の半分以下になる。成分は double で持ち、商は double で求め、余り x - q y は fma 2 回ずつで求める。
// |a|、|b| が 2^50 未満のとき、余りは 2^53 未満の整数になって丸めが入らない (商の計算の掛け算は 2^53 を超えうる)。
// Int が 64 bit より大きいときは、割り算を使わない Stein の方法 (2 進 gcd) の Z[i] 版を使う。a + b i が 1 + i で
// 割り切れるのは a と b の偶奇が同じときで、商は ((a + b) / 2) + ((b - a) / 2) i になる。両方から 1 + i を割れるだけ
// 割って奇数にし、ノルムの大きいほうから小さいほうの単位倍を引く。どちらも奇数なら差は必ず 1 + i で割れるので、
// 引いたあとに 1 + i を割れるだけ割る。共通に持っていた 1 + i は最後に掛け戻す。引くときは 4 つの単位 (±1、±i) の
// うち差のノルムが最小になるものを選ぶ (単位を掛けないと、x = 1、y = i のようなノルムの等しい組で回り続ける)。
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
// 符号つきの型に限るのは、整数の gcd を gcd<unsigned long long>(a, b) と型を書いて呼んだときに、この型が作られてエラーになるのを防ぐため。
template <class Int>
 requires(std::is_signed_v<Int>)
[[gnu::always_inline]] inline GaussianInteger<Int> gcd(const GaussianInteger<Int>& x, const GaussianInteger<Int>& y) {
 if constexpr(sizeof(Int) <= 8) {
  double a= (double)x.a, b= (double)x.b, c= (double)y.a, d= (double)y.b;
  while(c != 0 || d != 0) {
   const double inv= 1.0 / (c * c + d * d);
   const double qa= __builtin_nearbyint((a * c + b * d) * inv), qb= __builtin_nearbyint((b * c - a * d) * inv);
   const double ra= __builtin_fma(qb, d, __builtin_fma(-qa, c, a));   // a - (qa c - qb d)
   const double rb= __builtin_fma(-qb, c, __builtin_fma(-qa, d, b));  // b - (qa d + qb c)
   a= c, b= d, c= ra, d= rb;
  }
  return {(Int)a, (Int)b};
 } else {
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
}
