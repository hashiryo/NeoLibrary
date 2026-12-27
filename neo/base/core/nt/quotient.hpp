#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <tuple>
#include <vector>
#include "neo/base/core/nt/isqrt.hpp"
#include "neo/base/core/util/populate.hpp"
// floor(N/i) が同じになる i の区間を列挙する。N = 10 なら、q = 1, 2, 3, 5, 10 の 5 つで、
//   (1, 5, 10)、(2, 3, 5)、(3, 2, 3)、(5, 1, 2)、(10, 0, 1)
// を q の昇順で返す。tuple は (q, l, r) で、i in (l, r] のとき floor(N/i) = q。
// 区間の数は floor(2 sqrt(N)) ほど。小さい q の側は q を 1 から上げて N/q で区切り、残りの 1 個ずつの区間は
// l を sqrt(N) から下げて N/l で区切る。区間 1 つあたりの割り算は 1 回で、割り算は double で取る。
// N < 2^53 なら、丸めの誤差は 1/(q+1) より小さいので floor は正しく出る。2^53 <= N < 2^63 では同じ区切りを
// 整数の割り算で取る (double の割り算より遅いので、2^53 未満は double の道のまま)。区間の数は 2√N 個なので、
// N >= 2^63 では 2^32 個を超えてメモリに載らない (2^63 未満を受ける範囲とする)。
//
// 2 つの N の版は、(⌊X/d⌋, ⌊Y/d⌋, l, r) を 1 つの N の版と同じ q の昇順 (d の降順) で返す。
// d in (l, r] のとき 2 つの商がどちらも一定で、d は 1 から min(X, Y) までを隙間なく覆う。
//
// for_each_quotient は同じ区間を vector に積まずに f へ 1 つずつ渡す。問いごとに呼ぶときや、
// N が 2^53 以上で区間がメモリに載らないときに使う。
namespace quotient_internal {
using u64= unsigned long long;
using Interval= std::tuple<u64, u64, u64>;
using Interval2= std::tuple<u64, u64, u64, u64>;
using isqrt_internal::isqrt;
// 1 つの N の区間を f(q, l, r) に q の昇順で渡す。s = isqrt(N)。EXACT なら端を整数の割り算で出す。
template <bool EXACT, class F> [[gnu::always_inline]] inline void for_each_quotient_single(u64 N, u64 s, F& f) {
 const u64 n= N / (s + 1);
 u64 prev= N;
 for(u64 q= 1; q <= n; ++q) {
  const u64 x= EXACT ? N / (q + 1) : (u64)((double)N / (q + 1));
  f(q, x, prev);
  prev= x;
 }
 for(u64 l= s; l >= 1; --l) {
  f(EXACT ? N / l : (u64)((double)N / l), l - 1, l);
  if(l == 1) break;
 }
}
// 2 つの N の区間を f(qx, qy, l, r) に q の昇順 (d の降順) で渡す。s = isqrt(min(X, Y))。
// d <= s はどちらの商も毎回変わるので 1 個ずつ、d > s は両方の切れ目が重なる所まで大きい d から下げる。
// EXACT なら切れ目を整数の割り算で出す。
template <bool EXACT, class F> [[gnu::always_inline]] inline void for_each_quotient_pair(u64 X, u64 Y, u64 s, F& f) {
 u64 r= X < Y ? X : Y;
 while(r > s) {
  const u64 qx= X / r, qy= Y / r;
  u64 l= EXACT ? std::max(X / (qx + 1), Y / (qy + 1))
               : std::max((u64)((double)X / (qx + 1)), (u64)((double)Y / (qy + 1)));
  if(l < s) l= s;
  f(qx, qy, l, r);
  r= l;
 }
 for(u64 l= s; l >= 1; --l) {
  f(EXACT ? X / l : (u64)((double)X / l), EXACT ? Y / l : (u64)((double)Y / l), l - 1, l);
  if(l == 1) break;
 }
}
// 相異なる商の値 (floor(N/i) がとる値) を、添字 first から last の手前まで昇順に f へ渡す。
// 添字は 0 から size - 1 までで、size = s + N / (s + 1)。添字 r < s の値は r + 1 で、
// r >= s の値は floor(N / (size - r))。N < 2^53 では割り算を double で取り、32 個まとめて f を呼ぶ。
template <bool EXACT, class F> [[gnu::always_inline]] inline void for_each_quotient_value_range(u64 N, u64 s, u64 size, u64 first, u64 last, F& f) {
 if(first >= last) return;
 const u64 prefix_end= std::min(last, s);
 for(u64 r= first; r < prefix_end; ++r) f(r + 1);
 if(last <= s) return;
 u64 d= size - std::max(first, s);
 const u64 stop= size - last;
 if constexpr(EXACT) {
  for(; d > stop; --d) f(N / d);
 } else {
  const double nd= (double)N;
  // small より大きい d では floor(N / d) < 2^31 なので、int に直してから渡す。
  const u64 small= N >> 31;
  for(; d > stop + 31; d-= 32) {
   const int top= (int)d;
   // 32 個の商を先にまとめて計算してから f に渡す。割り算と f の書き込みを混ぜるより速い。
   if(d - 31 > small) {
    int q[32];
    for(int k= 0; k < 32; ++k) q[k]= (int)(nd / (double)(top - k));
    for(int k= 0; k < 32; ++k) f((u64)q[k]);
   } else {
    u64 q[32];
    for(int k= 0; k < 32; ++k) q[k]= (u64)(nd / (double)(top - k));
    for(int k= 0; k < 32; ++k) f(q[k]);
   }
  }
  for(; d > stop; --d) {
   if(d > small) f((u64)(int)(nd / (double)(int)d));
   else f((u64)(nd / (double)(int)d));
  }
 }
}
}  // namespace quotient_internal
// floor(N/i) が同じになる i の区間 (q, l, r) を、q の昇順で f に渡す。vector を作らない。
template <class F> inline void for_each_quotient(unsigned long long N, F f) {
 if(!N) return;
 const unsigned long long s= quotient_internal::isqrt(N);
 if(N < (1ull << 53)) quotient_internal::for_each_quotient_single<false>(N, s, f);
 else quotient_internal::for_each_quotient_single<true>(N, s, f);
}
// floor(X/d) と floor(Y/d) がどちらも変わらない d の区間 (qx, qy, l, r) を、q の昇順 (d の降順) で f に渡す。
template <class F> inline void for_each_quotient(unsigned long long X, unsigned long long Y, F f) {
 if(!X || !Y) return;
 const unsigned long long s= quotient_internal::isqrt(X < Y ? X : Y);
 if(X < (1ull << 53) && Y < (1ull << 53)) quotient_internal::for_each_quotient_pair<false>(X, Y, s, f);
 else quotient_internal::for_each_quotient_pair<true>(X, Y, s, f);
}
// 相異なる商の値 (floor(N/i) がとる値) を昇順で f に渡す。区間の端は渡さない。
// 添字の数は size() = floor(sqrt N) + N / (floor(sqrt N) + 1) で、添字 r の値は、
// r < floor(sqrt N) なら r + 1、そうでなければ floor(N / (size() - r))。
template <class F> inline void for_each_quotient_value(unsigned long long N, F f) {
 if(!N) return;
 const unsigned long long s= quotient_internal::isqrt(N);
 const unsigned long long size= s + N / (s + 1);
 if(N < (1ull << 53)) quotient_internal::for_each_quotient_value_range<false>(N, s, size, 0, size, f);
 else quotient_internal::for_each_quotient_value_range<true>(N, s, size, 0, size, f);
}
// 相異なる商の値のうち、昇順の添字 [first, last) の分だけを f に渡す。last は size() 以下。
template <class F> inline void for_each_quotient_value(unsigned long long N, unsigned long long first, unsigned long long last, F f) {
 if(!N || first >= last) return;
 const unsigned long long s= quotient_internal::isqrt(N);
 const unsigned long long size= s + N / (s + 1);
 assert(last <= size);
 if(N < (1ull << 53)) quotient_internal::for_each_quotient_value_range<false>(N, s, size, first, last, f);
 else quotient_internal::for_each_quotient_value_range<true>(N, s, size, first, last, f);
}
inline std::vector<std::tuple<unsigned long long, unsigned long long, unsigned long long>>
enumerate_quotients(unsigned long long N) {
 if(!N) return {};
 using namespace quotient_internal;
 using quotient_internal::u64;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
 const u64 s= isqrt(N);
 std::vector<Interval> ret;
 ret.reserve(2 * s + 1);
 auto push= [&ret](u64 q, u64 l, u64 r) { ret.emplace_back(q, l, r); };
 if(N < (1ull << 53)) for_each_quotient_single<false>(N, s, push);
 else for_each_quotient_single<true>(N, s, push);
 return ret;
}
// floor(X/d) と floor(Y/d) がどちらも変わらない d の区間を、q の昇順 (d の降順) で返す。
inline std::vector<std::tuple<unsigned long long, unsigned long long, unsigned long long, unsigned long long>>
enumerate_quotients(unsigned long long X, unsigned long long Y) {
 if(!X || !Y) return {};
 using namespace quotient_internal;
 using quotient_internal::u64;
 const u64 s= isqrt(X < Y ? X : Y);
 std::vector<Interval2> ret;
 ret.reserve(2 * s + 1);
 auto push= [&ret](u64 qx, u64 qy, u64 l, u64 r) { ret.emplace_back(qx, qy, l, r); };
 if(X < (1ull << 53) && Y < (1ull << 53)) for_each_quotient_pair<false>(X, Y, s, push);
 else for_each_quotient_pair<true>(X, Y, s, push);
 return ret;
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
  u64 k= isqrt_internal::isqrt(N_);
  while(k > 0 && k * k > N_) --k;
  while((k + 1) <= N_ / (k + 1)) ++k;
  K= k;
  const std::size_t len= 2 * K + 1;
  X.reserve(len), populate_internal::advise_huge(X.data(), len * sizeof(T)), X.resize(len);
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
 // 表を値で受けるので、a * P + b * Q のような式では、途中の一時の表を写さずに使い回す。
 friend CumSumQuotient operator-(CumSumQuotient x) {
  for(T& v: x.X) v= -v;
  return x;
 }
 friend CumSumQuotient operator+(CumSumQuotient x, const CumSumQuotient& y) { return x+= y, x; }
 friend CumSumQuotient operator-(CumSumQuotient x, const CumSumQuotient& y) { return x-= y, x; }
 friend CumSumQuotient operator*(CumSumQuotient x, T a) { return x*= a, x; }
 friend CumSumQuotient operator*(T a, CumSumQuotient x) { return x*= a, x; }
};
