#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <tuple>
#include <vector>
// floor(N/i) が同じになる i の区間を列挙する。N = 10 なら、q = 1, 2, 3, 5, 10 の 5 つで、
//   (1, 5, 10)、(2, 3, 5)、(3, 2, 3)、(5, 1, 2)、(10, 0, 1)
// を q の昇順で返す。tuple は (q, l, r) で、i in (l, r] のとき floor(N/i) = q。
// 区間の数は floor(2 sqrt(N)) ほど。小さい q の側は q を 1 から上げて N/q で区切り、残りの 1 個ずつの区間は
// l を sqrt(N) から下げて N/l で区切る。区間 1 つあたりの割り算は 1 回で、割り算は double で取る。
// N < 2^53 なら、丸めの誤差は 1/(q+1) より小さいので floor は正しく出る。2^53 <= N < 2^63 では同じ区切りを
// 整数の割り算で取る (double の割り算より遅いので、2^53 未満は double の道のまま)。区間の数は 2√N 個なので、
// N >= 2^63 では 2^32 個を超えてメモリに載らない (2^63 未満を受ける範囲とする)。
//
// 2 つの N の版は、(⌊X/d⌋, ⌊Y/d⌋, l, r) を d の昇順で返す。d in (l, r] のとき 2 つの商がどちらも一定で、
// d は 1 から min(X, Y) までを隙間なく覆う。1 つの N の版は q の昇順 (d の降順) なので向きが逆だが、
// d を 1 から進めて使う側 (商の区間をまとめて足すループ) にそのまま合う方を選んだ。
namespace quotient_internal {
using u64= unsigned long long;
using Interval= std::tuple<u64, u64, u64>;
using Interval2= std::tuple<u64, u64, u64, u64>;
// floor(sqrt(N))。u64 の全域で正しく出す (s * s のあふれを避ける)。
inline u64 isqrt(u64 N) {
 u64 s= (u64)std::sqrt((long double)N);
 while(s > 0 && s > N / s) --s;
 while((s + 1) <= N / (s + 1)) ++s;
 return s;
}
// 1 つの N の区間。EXACT なら端を整数の割り算で出す。
template <bool EXACT> std::vector<Interval> enumerate_quotients_single(u64 N) {
 std::vector<Interval> ret;
 const u64 s= isqrt(N);
 ret.reserve(2 * s + 1);
 const u64 n= N / (s + 1);
 u64 prev= N;
 for(u64 q= 1; q <= n; ++q) {
  const u64 x= EXACT ? N / (q + 1) : (u64)((double)N / (q + 1));
  ret.emplace_back(q, x, prev);
  prev= x;
 }
 for(u64 l= s; l >= 1; --l) {
  ret.emplace_back(EXACT ? N / l : (u64)((double)N / l), l - 1, l);
  if(l == 1) break;
 }
 return ret;
}
// 2 つの N の区間。d <= floor(sqrt(min(X, Y))) はどちらの商も毎回変わるので 1 個ずつ、その上は両方の
// 切れ目が重なる所まで飛ばす。EXACT なら飛ばす端を整数の割り算で出す。
template <bool EXACT> std::vector<Interval2> enumerate_quotients_pair(u64 X, u64 Y) {
 std::vector<Interval2> ret;
 const u64 L= X < Y ? X : Y, s= isqrt(L);
 ret.reserve(2 * s + 1);
 for(u64 l= 1; l <= s; ++l) ret.emplace_back(X / l, Y / l, l - 1, l);
 for(u64 l= s + 1, r; l <= L; l= r + 1) {
  const u64 qx= X / l, qy= Y / l;
  r= EXACT ? std::min(X / qx, Y / qy) : std::min((u64)((double)X / qx), (u64)((double)Y / qy));
  ret.emplace_back(qx, qy, l - 1, r);
 }
 return ret;
}
}  // namespace quotient_internal
inline std::vector<std::tuple<unsigned long long, unsigned long long, unsigned long long>>
enumerate_quotients(unsigned long long N) {
 if(!N) return {};
 if(N < (1ull << 53)) return quotient_internal::enumerate_quotients_single<false>(N);
 return quotient_internal::enumerate_quotients_single<true>(N);
}
// floor(X/d) と floor(Y/d) がどちらも変わらない d の区間を、d の昇順で返す。
inline std::vector<std::tuple<unsigned long long, unsigned long long, unsigned long long, unsigned long long>>
enumerate_quotients(unsigned long long X, unsigned long long Y) {
 if(!X || !Y) return {};
 if(X < (1ull << 53) && Y < (1ull << 53)) return quotient_internal::enumerate_quotients_pair<false>(X, Y);
 return quotient_internal::enumerate_quotients_pair<true>(X, Y);
}
// F(n) = sum_{i=1}^n f(i) を、n in S = {floor(N/x) | 1 <= x <= N} の所だけ持つ配列。
// i <= K = floor(sqrt(N)) は X[i]、i > K は X[K + N/i] に置く (S の要素は K 以下と、N/j の形の 2 種類しかない)。
// ベクトルと同じく +、-、スカラー倍ができる。add(i, v) は f(i) <- f(i) + v で、F(n) を n >= i の所へ足す。
// 今の Library の CumSumQuotient の add は、i > K + N/i のときに何もしない (i が N/j の形の大きい値のとき)。
// ここでは X[K + j] (j <= N/i) と X[i..K] の両方を足す形にして、どの i でも正しく動くようにした。
template <class T> struct CumSumQuotient {
 using u64= unsigned long long;
 u64 N;
 std::size_t K;
 std::vector<T> X;
 explicit CumSumQuotient(u64 N_): N(N_) {
  u64 k= std::sqrt((long double)N_);
  while(k > 0 && k * k > N_) --k;
  while((k + 1) <= N_ / (k + 1)) ++k;
  K= k, X.assign(2 * K + 1, T());
 }
 [[gnu::always_inline]] std::size_t index(u64 n) const { return n > K ? K + N / n : n; }
 // n in S
 [[gnu::always_inline]] T& operator[](u64 n) { return X[index(n)]; }
 [[gnu::always_inline]] T operator()(u64 n) const { return X[index(n)]; }
 // f(i) <- f(i) + v。F(n) を n >= i の所へ足す。
 void add(u64 i, T v) {
  assert(1 <= i && i <= N);
  const u64 jm= std::min<u64>(N / i, K);
  for(u64 j= 1; j <= jm; ++j) X[K + j]+= v;
  for(u64 n= std::max<u64>(i, 1); n <= K; ++n) X[n]+= v;
 }
 // F(n) = sum_{i=1}^n f(i)
 [[gnu::always_inline]] T sum(u64 n) const { return X[index(n)]; }
 // F(N)。N = 1 では K + 1 が N の位置と違うので、N の位置を引く (Library は X[K + 1] を返していた)。
 [[gnu::always_inline]] T sum() const { return N ? X[index(N)] : T(); }
 CumSumQuotient& operator+=(const CumSumQuotient& r) {
  for(std::size_t i= 0; i < X.size(); ++i) X[i]+= r.X[i];
  return *this;
 }
 CumSumQuotient& operator-=(const CumSumQuotient& r) {
  for(std::size_t i= 0; i < X.size(); ++i) X[i]-= r.X[i];
  return *this;
 }
 CumSumQuotient& operator*=(T a) {
  for(std::size_t i= 0; i < X.size(); ++i) X[i]*= a;
  return *this;
 }
 CumSumQuotient operator-() const {
  CumSumQuotient ret= *this;
  for(std::size_t i= 0; i < ret.X.size(); ++i) ret.X[i]= -ret.X[i];
  return ret;
 }
 CumSumQuotient operator+(const CumSumQuotient& r) const { return CumSumQuotient(*this)+= r; }
 CumSumQuotient operator-(const CumSumQuotient& r) const { return CumSumQuotient(*this)-= r; }
 CumSumQuotient operator*(T a) const { return CumSumQuotient(*this)*= a; }
 friend CumSumQuotient operator*(T a, const CumSumQuotient& x) { return x * a; }
};
