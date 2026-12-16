#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/nt/enumerate_primes.hpp"
#include "neo/base/core/nt/quotient.hpp"
// Lucy_Hedgehog の DP で、n 以下の素数の k 乗和 Σ_{p ≤ n} p^k (k = 0, 1, ..., D) を、n ∈ S = {⌊N/i⌋ | 1 ≤ i ≤ N} の
// 所だけに持つ表を D + 1 本作る。Θ(N^{3/4} / log N) 時間、Θ((D + 1) √N) の場所。表は CumSumQuotient<T> で、S のどの値を
// 引いても Σ_{p ≤ v} p^k が出る。1 つの次数 k だけが要るときは power_sum_on_primes を使う (篩の走査が 1 本になり、
// 場所は Θ(√N)、k = 0 と k = 1 は掛け算の回数も減らしてある)。
//
// 初期値は「2 以上 n 以下の整数の k 乗和」とする。i(i+1)...(i+j-1) の n までの和は n(n+1)...(n+j)/(j+1) になり、
// i(i+1)...(i+d-1) = Σ_{j≤d} c_{d,j} i^j (c は第 1 種 Stirling 数) なので、B_d(n) = Σ_{i≤n} i(i+1)...(i+d-1) から
// 小さい d の順に Σ_{j<d} c_{d,j} (Σ_{i≤n} i^j) を引くと Σ_{i≤n} i^d になる。c は stir の漸化式
// c_{d,j} = c_{d-1,j-1} + (d - 1) c_{d-1,j} で作る。
//
// 次に小さい素数 p から順に、v ≥ p^2 の v で X[v] -= p^d (X[⌊v/p⌋] - X[p-1]) と引く。p を処理する前の X[p-1] は
// p より小さい素数の k 乗和になっているので、⌊v/p⌋ 以下で p より小さい素数の分を打ち消し、最小の素因数が p の数の
// 寄与だけを消す。v は ⌊N/i⌋ の形の値しか現れないので、商の配列の上で i を動かす。⌊v/p⌋ は v = ⌊N/i⌋ なら ⌊⌊N/i⌋/p⌋ =
// ⌊N/(ip)⌋ で、これも S の要素になる。
//
// ⌊⌊N/i⌋/p⌋ と ⌊n/p⌋ の割り算は double で行う。正しく丸めた商は真の値と (v/p) 2^-53 しか違わず、端数は 1/p 以上なので、
// v < 2^52 なら切り捨てが 1 つずれることはない。0 ≤ N < 2^50 を受け、範囲の外は assert で止める。
// N = 0 では、和はすべて 0 になる (空の和)。
//
// 表 P が Σ_{p ≤ v} g(p) のとき、g が加法的なら additive_sum(P, f) で Σ_{n≤N} f(n) が、乗法的なら
// multiplicative_sum(P, f) で Σ_{n≤N} f(n) が出る。f は f(p, e) = f(p^e) を返す呼び出し可能なもの。
// どちらも min_25 篩の形で、素数の上で g に一致する完全乗法的な延長を使い、素因数の最小の素数の順に再帰する。
namespace sum_on_primes_internal {
using u64= unsigned long long;
// 次数 k の初期値 (2 以上 v 以下の整数の k 乗和) を X に書く。X の 2 つの並びは、小さい側が v = n、大きい側が v = N / n。
// k >= 2 は sums_of_powers_on_primes と同じ Stirling 数の式を行の分だけ使う。
template <class T> void init_power_sums(std::vector<T>& X, std::size_t K, u64 N, std::size_t k) {
 X[0]= T() - T(1);  // 添字 0 は使わないが、sums_of_powers_on_primes の表と同じ値にしておく
 if(k == 0) {
  for(std::size_t n= 1; n <= K; ++n) X[n]= T(n) - T(1);
  for(std::size_t n= 1; n <= K; ++n) X[n + K]= T(N / n) - T(1);
  return;
 }
 if(k == 1) {
  for(std::size_t n= 1; n <= K; ++n) X[n]= T(n) * T(n + 1) / 2 - T(1);
  for(std::size_t n= 1; n <= K; ++n) {
   const u64 v= N / n;
   X[n + K]= T(v) * T(v + 1) / 2 - T(1);
  }
  return;
 }
 // 第 1 種 Stirling 数 c(j, d) (i(i+1)…(i+j-1) = Σ_{d≤j} c(j,d) i^d) の三角を作り、
 // B_j(v) = Σ_{i≤v} i(i+1)…(i+j-1) = v(v+1)…(v+j)/(j+1) から S_j(v) を小さい j の順に解く。
 const std::size_t W= k + 1;
 std::vector<T> c(W * W, T());
 c[0]= T(1);
 for(std::size_t j= 1; j <= k; ++j) {
  c[j * W + j]= T(1);
  for(std::size_t d= 1; d < j; ++d) c[j * W + d]= c[(j - 1) * W + d - 1] + c[(j - 1) * W + d] * T(j - 1);
 }
 std::vector<T> s(W);
 const auto sum_at= [&](u64 v) {
  const T tv= T(v);
  s[0]= tv;
  T prd= tv;
  for(std::size_t j= 1; j <= k; ++j) {
   prd*= tv + T(j);
   T b= prd / T(j + 1);
   for(std::size_t d= 1; d < j; ++d) b-= c[j * W + d] * s[d];
   s[j]= b;
  }
  return s[k];
 };
 for(std::size_t n= 1; n <= K; ++n) X[n]= sum_at(n) - T(1);
 for(std::size_t n= 1; n <= K; ++n) X[n + K]= sum_at(N / n) - T(1);
}
// 次数 k >= 1 の篩を 1 本回す。ps は √N 以下の素数で、pw_of(p) が p^k。
template <class T, class PW> void sieve_powers(std::vector<T>& X, std::size_t K, u64 N, const std::vector<unsigned>& ps, const PW& pw_of) {
 for(unsigned p: ps) {
  const u64 q= (u64)p * p, M= N / p;
  const std::size_t t= K / p, u= std::min<u64>(K, N / q);
  const T tk= X[p - 1], pw= pw_of(p);
  for(std::size_t n= 1; n <= t; ++n) X[n + K]-= (X[n * p + K] - tk) * pw;
  for(std::size_t n= t + 1; n <= u; ++n) X[n + K]-= (X[(std::size_t)((double)M / n)] - tk) * pw;
  for(u64 n= K; n >= q; --n) X[(std::size_t)n]-= (X[(std::size_t)((double)n / p)] - tk) * pw;
 }
}
// k = 0 の篩。p^0 = 1 の掛け算を省く。
template <class T> void sieve_counts(std::vector<T>& X, std::size_t K, u64 N, const std::vector<unsigned>& ps) {
 for(unsigned p: ps) {
  const u64 q= (u64)p * p, M= N / p;
  const std::size_t t= K / p, u= std::min<u64>(K, N / q);
  const T tk= X[p - 1];
  for(std::size_t n= 1; n <= t; ++n) X[n + K]-= X[n * p + K] - tk;
  for(std::size_t n= t + 1; n <= u; ++n) X[n + K]-= X[(std::size_t)((double)M / n)] - tk;
  for(u64 n= K; n >= q; --n) X[(std::size_t)n]-= X[(std::size_t)((double)n / p)] - tk;
 }
}
}  // namespace sum_on_primes_internal
// 1 つの次数 k だけを篩い、Σ_{p ≤ v} p^k の表を 1 本返す。Θ(N^{3/4} / log N) 時間、Θ(√N) の場所。
// k = 0 (π) と k = 1 (素数の和) は、自己完結の Lucy の DP と同じ形のループにしてある (k = 0 は掛け算を省く)。
template <class T> CumSumQuotient<T> power_sum_on_primes(unsigned long long N, std::size_t k) {
 assert(N < (1ull << 50));
 CumSumQuotient<T> ret(N);
 if(N == 0) return ret;  // Σ_{p ≤ 0} p^k = 0。X は 0 のまま返す
 const std::size_t K= ret.K;
 sum_on_primes_internal::init_power_sums(ret.X, K, N, k);
 const std::vector<unsigned> ps= enumerate_primes((unsigned)K);
 if(k == 0) sum_on_primes_internal::sieve_counts(ret.X, K, N, ps);
 else if(k == 1) sum_on_primes_internal::sieve_powers(ret.X, K, N, ps, [](unsigned p) { return T(p); });
 else {
  const auto pw_of= [k](unsigned p) {
   T v= T(1), b= T(p);
   for(std::size_t e= k; e; e>>= 1) {
    if(e & 1) v*= b;
    b*= b;
   }
   return v;
  };
  sum_on_primes_internal::sieve_powers(ret.X, K, N, ps, pw_of);
 }
 return ret;
}
template <class T> std::vector<CumSumQuotient<T>> sums_of_powers_on_primes(unsigned long long N, std::size_t D) {
 assert(N < (1ull << 50));
 std::vector<CumSumQuotient<T>> ret(D + 1, CumSumQuotient<T>(N));
 if(N == 0) return ret;  // Σ_{p ≤ 0} p^d = 0。どの表も 0 のまま返す
 const std::size_t K= ret[0].K;
 for(std::size_t n= 1, d= 0; n <= K; ++n, d= 0)
  for(T prd= n; d <= D; prd*= (n + ++d)) ret[d].X[n]= prd / (d + 1);
 for(std::size_t n= 1, d= 0; n <= K; ++n, d= 0)
  for(T prd= N / n; d <= D; prd*= ((N / n) + ++d)) ret[d].X[n + K]= prd / (d + 1);
 if(D >= 2) {
  std::vector<T> stir(D + 1, 0);
  stir[1]= 1;
  for(std::size_t d= 2; d <= D; stir[d++]= 1) {
   for(std::size_t j= d; --j;) stir[j]= stir[j - 1] + stir[j] * (d - 1);
   for(std::size_t j= 1; j < d; ++j) ret[d]-= stir[j] * ret[j];
  }
 }
 for(std::size_t d= 0; d <= D; ++d)
  for(T& x: ret[d].X) x-= T(1);
 for(unsigned p: enumerate_primes((unsigned)K)) {
  const unsigned long long q= (unsigned long long)p * p, M= N / p;
  const std::size_t t= K / p, u= std::min<unsigned long long>(K, N / q);
  T pw= 1;
  for(std::size_t d= 0; d <= D; ++d, pw*= p) {
   auto& X= ret[d].X;
   const T tk= X[p - 1];
   for(std::size_t n= 1; n <= t; ++n) X[n + K]-= (X[n * p + K] - tk) * pw;
   for(std::size_t n= t + 1; n <= u; ++n) X[n + K]-= (X[(std::size_t)((double)M / n)] - tk) * pw;
   for(unsigned long long n= K; n >= q; --n) X[(std::size_t)n]-= (X[(std::size_t)((double)n / p)] - tk) * pw;
  }
 }
 return ret;
}
// P が Σ_{p ≤ v} f(p, 1) のとき、加法的な f について Σ_{n≤N} f(n) を返す。f(n) = Σ_{p^e || n} f(p, e) なので、
// Σ_{n≤N} f(n) = Σ_{p^e ≤ N} (f(p, e) - f(p, e - 1)) ⌊N/p^e⌋ を、⌊N/p⌋ の側は P(⌊N/d⌋) を ⌊N/d⌋ の同じ所でまとめて足す。
template <class T, class F> T additive_sum(const CumSumQuotient<T>& P, const F& f) {
 assert(P.N < (1ull << 50));
 if(P.N == 0) return T();  // Σ_{n ≤ 0} f(n) = 0
 T ret= P.sum();
 for(unsigned long long d= 2, nN, nd; (nN= (unsigned long long)((double)P.N / d)); d= nd)
  ret+= P(nN) * ((nd= (unsigned long long)((double)P.N / nN + 1)) - d);
 for(unsigned long long p: enumerate_primes((unsigned)P.K))
  for(unsigned long long pw= (unsigned long long)p * p, e= 2; pw <= P.N; ++e) {
   ret+= (f(p, e) - f(p, e - 1)) * (P.N / pw);
   if(pw > P.N / p) break;  // pw を p 倍するとあふれる所で止める (次の pw は N を超える)
   pw*= p;
  }
 return ret;
}
// P が Σ_{p ≤ v} f(p, 1) のとき、乗法的な f について Σ_{n≤N} f(n) を返す。素数の上で f(p, 1) に一致する完全乗法的な
// g の和 G(v) = Σ_{n≤v} g(n) を、P をその場で書き換えて作る (min_25 篩)。G は、最小の素因数が p の数を p の大きい順に
// 足し上げる形で、G(v) += f(p, 1) (G(⌊v/p⌋) - G(p - 1)) を v ≥ p^2 で行うと、素数の上の値が残って G になる。
// その後、n のうち素数の部分を g で、p^e の部分を f(p, e) で数える再帰 (最小の素因数が p で、p より大きい素因数だけを
// 持つ数に分ける) を回すと、Σ_{n≤N} f(n) = G(N) + Σ ... になる。
template <class T, class F> T multiplicative_sum(CumSumQuotient<T> P, const F& f) {
 assert(P.N < (1ull << 50));
 if(P.N == 0) return T();  // Σ_{n ≤ 0} f(n) = 0 (P.X を書き換える前の空の和)
 const auto ps= enumerate_primes((unsigned)P.K);
 const std::size_t psz= ps.size();
 for(std::size_t j= psz; j--;) {
  const unsigned long long p= ps[j], M= P.N / p, q= p * p;
  const std::size_t t= P.K / p, u= std::min<unsigned long long>(P.K, P.N / q);
  const T tk= P.X[p - 1];
  for(unsigned long long i= q; i <= P.K; ++i) P.X[(std::size_t)i]+= (P.X[(std::size_t)((double)i / p)] - tk) * f(p, 1);
  for(std::size_t i= u; i > t; --i) P.X[i + P.K]+= (P.X[(std::size_t)((double)M / i)] - tk) * f(p, 1);
  for(std::size_t i= t; i; --i) P.X[i + P.K]+= (P.X[i * p + P.K] - tk) * f(p, 1);
 }
 for(T& x: P.X) x+= T(1);
 auto dfs= [&](auto& rc, unsigned long long n, std::size_t bg, T cf) -> T {
  if(cf == T(0)) return T(0);
  T ret= cf * P(n);
  for(std::size_t i= bg; i < psz; ++i) {
   const unsigned long long p= ps[i], q= p * p;
   unsigned long long nn= n / q;
   if(!nn) break;
   for(int e= 2; nn; nn/= p, ++e) ret+= rc(rc, nn, i + 1, cf * (f(p, e) - f(p, 1) * f(p, e - 1)));
  }
  return ret;
 };
 return dfs(dfs, P.N, 0, T(1));
}
