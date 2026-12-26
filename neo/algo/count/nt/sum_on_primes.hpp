#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>
#include "neo/algo/count/nt/MultiplicativePrefixSums.hpp"
#include "neo/base/core/nt/enumerate_primes.hpp"
#include "neo/base/core/nt/isqrt.hpp"
#include "neo/base/core/nt/quotient.hpp"
// Lucy_Hedgehog の DP で、n 以下の素数の k 乗和 Σ_{p ≤ n} p^k (k = 0, 1, ..., D) を、n ∈ S = {⌊N/i⌋ | 1 ≤ i ≤ N} の
// 所だけに持つ表を D + 1 本作る。Θ(N^{3/4} / log N) 時間、Θ((D + 1) √N) の場所。表は CumSumQuotient<T> で、S のどの値を
// 引いても Σ_{p ≤ v} p^k が出る。1 つの次数 k だけが要るときは power_sum_on_primes を使う (篩の走査が 1 本になり、
// 場所は Θ(√N)、k = 0 と k = 1 は掛け算の回数も減らしてある)。
//
// 初期値は「2 以上 n 以下の整数の k 乗和」とする。i(i+1)...(i+j-1) の n までの和は n(n+1)...(n+j)/(j+1) になり、
// i(i+1)...(i+d-1) = Σ_{j≤d} c_{d,j} i^j (c は第 1 種 Stirling 数) なので、B_d(n) = Σ_{i≤n} i(i+1)...(i+d-1) から
// 小さい d の順に Σ_{j<d} c_{d,j} (Σ_{i≤n} i^j) を引くと Σ_{i≤n} i^d になる。c は stir の漸化式
// c_{d,j} = c_{d-1,j-1} + (d - 1) c_{d-1,j} で作る。d + 1 で割る所は、T が法の剰余環なら 1/(d + 1) を前計算して掛け、
// 整数の型なら整数の割り算のままにする (整数の型では 1/(d + 1) が 0 になる)。
//
// 次に小さい素数 p から順に、v ≥ p^2 の v で X[v] -= p^d (X[⌊v/p⌋] - X[p-1]) と引く。p を処理する前の X[p-1] は
// p より小さい素数の k 乗和になっているので、⌊v/p⌋ 以下で p より小さい素数の分を打ち消し、最小の素因数が p の数の
// 寄与だけを消す。v は ⌊N/i⌋ の形の値しか現れないので、商の配列の上で i を動かす。⌊v/p⌋ は v = ⌊N/i⌋ なら ⌊⌊N/i⌋/p⌋ =
// ⌊N/(ip)⌋ で、これも S の要素になる。
//
// ⌊⌊N/i⌋/p⌋ と ⌊n/p⌋ の割り算は double で行う。正しく丸めた商は真の値と (v/p) 2^-53 しか違わず、端数は 1/p 以上なので、
// v < 2^52 なら切り捨てが 1 つずれることはない。いちばん回数の多い ⌊M/n⌋ (n は 1 段の中で連続) は、割り算の代わりに
// 1/n の表との積で求める (Recip)。0 ≤ N < 2^50 を受け、範囲の外は assert で止める。
// N = 0 では、和はすべて 0 になる (空の和)。
//
// 篩は、同じ素数の間は次数の表を 1 本のループで更新する (次数 0 の表は p^0 = 1 なので掛け算を省く)。
// 小さい方の表 (v ≤ K) は ⌊v/p⌋ が同じ v の組をまとめて回し、大きい方の表 (v = N/n) のうち v/p が小さい方の表にある
// 所は ⌊N/(np)⌋ が同じ n の組をまとめて回す。組ごとに表の値の差と p^d の掛け算を 1 回だけ計算し、あとは足し引きだけで
// 直す。大きい方の表は ⌊N/(np)⌋ ≤ √(N/p)/3 の所 (組の長さがそろう所) でだけ組に分け、それより大きい所は
// 1 つずつ回す。次数の数がコンパイル時に決まる D ≤ 3 は次数を展開した形で回し、D ≥ 4 は次数を実行時に回す。
// 素数の判定は次数 0 の表の差 (p が素数なら X[p] - X[p-1] = 1、合成数なら 0) で行う。次数 0 の表は重みが 1 なので、
// 法が 2 以上なら差は 1 mod M のまま (法が 1 ならどの表も 0 なので篩わなくてよい)。power_sum_on_primes の k = 0 も同じで、
// k ≥ 1 は p^k が法で 0 になりうるので enumerate_primes を使う。素数の判定と 1/(d + 1) の判定に T の等号比較を使う。
//
// N が 2^25 以上のときは、篩を MultiplicativePrefixSums (小さい素因数を切り離し、残りの組を直接数える形) に回す。
// 手元 (M2) では、小さい N は上の篩が速く、2^25 のあたりで入れ替わり、N = 10^12 では 0.4 倍ほどの時間になる。
// このときの初期値は、表に置かずに、要る所の値だけを式から求める。
//
// 表 P が Σ_{p ≤ v} g(p) のとき、g が加法的なら additive_sum(P, f) で Σ_{n≤N} f(n) が、乗法的なら
// multiplicative_sum(P, f) で Σ_{n≤N} f(n) が出る。f は f(p, e) = f(p^e) を返す呼び出し可能なもの。
// multiplicative_sum は、MultiplicativePrefixSums に表を渡す。
namespace sum_on_primes_internal {
using u64= unsigned long long;
using isqrt_internal::isqrt;
// c で割る計算。T が割れる型 (法の剰余環など) なら 1/c を先に作って掛け、整数の型なら割り算のままにする。
template <class T> struct DivConst {
 T c, inv;
 bool use_mul;
 explicit DivConst(u64 d): c(d), inv(T(1) / T(d)), use_mul(inv * c == T(1)) {}
 [[gnu::always_inline]] T operator()(const T& x) const { return use_mul ? x * inv : x / c; }
};
// ⌊M/n⌋ (1 ≤ n ≤ K) を、1/n の表との積で求める。M + 1/2 は正確に表せて、積の誤差は 1/(2n) 未満なので
// (M < 2^51)、切り捨てが狂わない。表を引く n は篩の 1 段の中で連続する。手元 (M2) の N = 10^13 で表を作る段が 14 %
// 縮んだが、CI の x64 では差が出なかった (割り算の時間が、飛び飛びの読み込みの待ちに隠れる)。表は K + 1 個の double。
struct Recip {
 std::vector<double> r;
 explicit Recip(std::size_t K): r(K + 1) {
  for(std::size_t n= 1; n <= K; ++n) r[n]= 1.0 / double(n);
 }
 [[gnu::always_inline]] std::size_t operator()(double Mh, u64 n) const { return std::size_t(Mh * r[n]); }  // Mh = M + 1/2
};
// ⌊M/n⌋ が同じ j の n の組 [n0, n1] を n の昇順に f(j, n0, n1) へ渡す。n は [lo, hi]。lo は組の長さがそろう所を渡す。
template <class F> [[gnu::always_inline]] inline void for_each_quotient_block(u64 M, u64 lo, u64 hi, F&& f) {
 for(u64 n= lo; n <= hi;) {
  const std::size_t j= (std::size_t)((double)M / n);
  const u64 ne= std::min<u64>(hi, (u64)((double)M / j));
  f(j, n, ne);
  n= ne + 1;
 }
}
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
  const DivConst<T> half(2);
  for(std::size_t n= 1; n <= K; ++n) X[n]= half(T(n) * T(n + 1)) - T(1);
  for(std::size_t n= 1; n <= K; ++n) {
   const u64 v= N / n;
   X[n + K]= half(T(v) * T(v + 1)) - T(1);
  }
  return;
 }
 // 第 1 種 Stirling 数 c(j, d) (i(i+1)…(i+j-1) = Σ_{d≤j} c(j,d) i^d) の三角を作り、
 // B_j(v) = Σ_{i≤v} i(i+1)…(i+j-1) = v(v+1)…(v+j)/(j+1) から S_j(v) を小さい j の順に解く。
 const std::size_t W= k + 1;
 std::vector<T> c(W * W, T());
 std::vector<DivConst<T>> div;
 div.reserve(k + 1);
 for(std::size_t j= 0; j <= k; ++j) div.emplace_back(j + 1);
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
   T b= div[j](prd);
   for(std::size_t d= 1; d < j; ++d) b-= c[j * W + d] * s[d];
   s[j]= b;
  }
  return s[k];
 };
 for(std::size_t n= 1; n <= K; ++n) X[n]= sum_at(n) - T(1);
 for(std::size_t n= 1; n <= K; ++n) X[n + K]= sum_at(N / n) - T(1);
}
// 次数 k >= 1 の篩を 1 本回す。ps は √N 以下の素数で、pw_of(p) が p^k。
template <class T, class PW> void sieve_powers(std::vector<T>& X, std::size_t K, u64 N, const std::vector<unsigned>& ps, const PW& pw_of, const Recip& rc) {
 for(unsigned p: ps) {
  const u64 q= (u64)p * p, M= N / p;
  const std::size_t t= K / p, u= std::min<u64>(K, N / q);
  const T tk= X[p - 1], pw= pw_of(p);
  for(std::size_t n= 1; n <= t; ++n) X[n + K]-= (X[n * p + K] - tk) * pw;
  const u64 th= std::clamp<u64>(3 * isqrt(M), (u64)t, (u64)u);
  const double Mh= double(M) + 0.5;
  for(u64 n= t + 1; n <= th; ++n) X[n + K]-= (X[rc(Mh, n)] - tk) * pw;
  for_each_quotient_block(M, th + 1, u, [&](std::size_t j, u64 n0, u64 n1) {
   const T d= (X[j] - tk) * pw;
   for(std::size_t i= (std::size_t)n0 + K, ie= (std::size_t)n1 + K; i <= ie; ++i) X[i]-= d;
  });
  for(std::size_t j= t; j >= p; --j) {
   const T d= (X[j] - tk) * pw;
   const u64 vlo= (u64)j * p, vhi= std::min<u64>(K, vlo + p - 1);
   for(u64 v= vhi; v >= vlo; --v) X[(std::size_t)v]-= d;
  }
 }
}
// k = 0 の篩。p^0 = 1 の掛け算を省き、素数は表 X の差 (p が素数なら X[p] - X[p - 1] = 1) で見つける。
template <class T> void sieve_counts(std::vector<T>& X, std::size_t K, u64 N, const Recip& rc) {
 for(std::size_t p= 2; p <= K; ++p) {
  if(X[p] == X[p - 1]) continue;
  const u64 q= (u64)p * p, M= N / p;
  const std::size_t t= K / p, u= std::min<u64>(K, N / q);
  const T tk= X[p - 1];
  for(std::size_t n= 1; n <= t; ++n) X[n + K]-= X[n * p + K] - tk;
  const u64 th= std::clamp<u64>(3 * isqrt(M), (u64)t, (u64)u);
  const double Mh= double(M) + 0.5;
  for(u64 n= t + 1; n <= th; ++n) X[n + K]-= X[rc(Mh, n)] - tk;
  for_each_quotient_block(M, th + 1, u, [&](std::size_t j, u64 n0, u64 n1) {
   const T d= X[j] - tk;
   for(std::size_t i= (std::size_t)n0 + K, ie= (std::size_t)n1 + K; i <= ie; ++i) X[i]-= d;
  });
  for(std::size_t j= t; j >= p; --j) {
   const T d= X[j] - tk;
   const u64 vlo= (u64)j * p, vhi= std::min<u64>(K, vlo + p - 1);
   for(u64 v= vhi; v >= vlo; --v) X[(std::size_t)v]-= d;
  }
 }
}
// 次数 ND 本 (ND >= 2) の表を、同じ素数の間は 1 本のループで篩う。xs[d] が次数 d の表で、次数 0 は掛け算を省く。
// 素数は次数 0 の表の差で見つける。
template <std::size_t ND, class T> void sieve_power_sums(const std::array<T*, ND>& xs, std::size_t K, u64 N, const Recip& rc) {
 std::array<T, ND> tk, pw, dl;
 T* const x0= xs[0];
 for(std::size_t p= 2; p <= K; ++p) {
  if(x0[p] == x0[p - 1]) continue;
  const u64 q= (u64)p * p, M= N / p;
  const std::size_t t= K / p, u= std::min<u64>(K, N / q);
  tk[0]= x0[p - 1], pw[0]= T(1);
  for(std::size_t d= 1; d < ND; ++d) tk[d]= xs[d][p - 1], pw[d]= pw[d - 1] * T(p);
  for(std::size_t n= 1; n <= t; ++n) {
   const std::size_t i= n + K, j= n * p + K;
   x0[i]-= x0[j] - tk[0];
   for(std::size_t d= 1; d < ND; ++d) xs[d][i]-= (xs[d][j] - tk[d]) * pw[d];
  }
  const u64 th= std::clamp<u64>(3 * isqrt(M), (u64)t, (u64)u);
  const double Mh= double(M) + 0.5;
  for(u64 n= t + 1; n <= th; ++n) {
   const std::size_t j= rc(Mh, n), i= (std::size_t)n + K;
   x0[i]-= x0[j] - tk[0];
   for(std::size_t d= 1; d < ND; ++d) xs[d][i]-= (xs[d][j] - tk[d]) * pw[d];
  }
  for_each_quotient_block(M, th + 1, u, [&](std::size_t j, u64 n0, u64 n1) {
   dl[0]= x0[j] - tk[0];
   for(std::size_t d= 1; d < ND; ++d) dl[d]= (xs[d][j] - tk[d]) * pw[d];
   for(std::size_t i= (std::size_t)n0 + K, ie= (std::size_t)n1 + K; i <= ie; ++i) {
    x0[i]-= dl[0];
    for(std::size_t d= 1; d < ND; ++d) xs[d][i]-= dl[d];
   }
  });
  for(std::size_t j= t; j >= p; --j) {
   const u64 vlo= (u64)j * p, vhi= std::min<u64>(K, vlo + p - 1);
   dl[0]= x0[j] - tk[0];
   for(std::size_t d= 1; d < ND; ++d) dl[d]= (xs[d][j] - tk[d]) * pw[d];
   for(u64 v= vhi; v >= vlo; --v) {
    x0[v]-= dl[0];
    for(std::size_t d= 1; d < ND; ++d) xs[d][v]-= dl[d];
   }
  }
 }
}
// 次数 0 と 1 の 2 本 (素数の個数と和) の表を、1 本の配列に交互に並べて篩う。大きい側の表から小さい側の表を引くとき
// (⌊M/n⌋ の位置は飛び飛び)、2 本の値が同じキャッシュラインに載る。手順は sieve_power_sums<2> と同じ。
template <class T> void sieve_pair(T* x0, T* x1, std::size_t K, u64 N, const Recip& rc) {
 using P2= std::array<T, 2>;
 const std::size_t size= 2 * K + 1;
 std::vector<P2> Y(size);
 for(std::size_t i= 0; i < size; ++i) Y[i]= {x0[i], x1[i]};
 for(std::size_t p= 2; p <= K; ++p) {
  if(Y[p][0] == Y[p - 1][0]) continue;
  const u64 q= (u64)p * p, M= N / p;
  const std::size_t t= K / p, u= std::min<u64>(K, N / q);
  const P2 tk= Y[p - 1];
  const T pw= T(p);
  const auto drop= [&](const P2& s) __attribute__((always_inline)) { return P2{s[0] - tk[0], (s[1] - tk[1]) * pw}; };
  for(std::size_t n= 1; n <= t; ++n) {
   const P2 d= drop(Y[n * p + K]);
   Y[n + K][0]-= d[0], Y[n + K][1]-= d[1];
  }
  const u64 th= std::clamp<u64>(3 * isqrt(M), (u64)t, (u64)u);
  const double Mh= double(M) + 0.5;
  for(u64 n= t + 1; n <= th; ++n) {
   const P2 d= drop(Y[rc(Mh, n)]);
   Y[n + K][0]-= d[0], Y[n + K][1]-= d[1];
  }
  for_each_quotient_block(M, th + 1, u, [&](std::size_t j, u64 n0, u64 n1) {
   const P2 d= drop(Y[j]);
   for(std::size_t i= (std::size_t)n0 + K, ie= (std::size_t)n1 + K; i <= ie; ++i) Y[i][0]-= d[0], Y[i][1]-= d[1];
  });
  for(std::size_t j= t; j >= p; --j) {
   const u64 vlo= (u64)j * p, vhi= std::min<u64>(K, vlo + p - 1);
   const P2 d= drop(Y[j]);
   for(u64 v= vlo; v <= vhi; ++v) Y[v][0]-= d[0], Y[v][1]-= d[1];
  }
 }
 for(std::size_t i= 0; i < size; ++i) x0[i]= Y[i][0], x1[i]= Y[i][1];
}
// 次数 D + 1 本 (D >= 4) の表を、同じ素数の間は 1 本のループで篩う (次数の数がコンパイル時に決まらないとき)。
template <class T> void sieve_power_sums_any(std::vector<CumSumQuotient<T>>& ret, std::size_t K, u64 N, const Recip& rc) {
 const std::size_t D= ret.size() - 1;
 std::vector<T*> xs(D + 1);
 for(std::size_t d= 0; d <= D; ++d) xs[d]= ret[d].X.data();
 std::vector<T> tk(D + 1), pw(D + 1), dl(D + 1);
 T* const x0= xs[0];
 for(std::size_t p= 2; p <= K; ++p) {
  if(x0[p] == x0[p - 1]) continue;
  const u64 q= (u64)p * p, M= N / p;
  const std::size_t t= K / p, u= std::min<u64>(K, N / q);
  tk[0]= x0[p - 1], pw[0]= T(1);
  for(std::size_t d= 1; d <= D; ++d) tk[d]= xs[d][p - 1], pw[d]= pw[d - 1] * T(p);
  for(std::size_t n= 1; n <= t; ++n) {
   const std::size_t i= n + K, j= n * p + K;
   x0[i]-= x0[j] - tk[0];
   for(std::size_t d= 1; d <= D; ++d) xs[d][i]-= (xs[d][j] - tk[d]) * pw[d];
  }
  const u64 th= std::clamp<u64>(3 * isqrt(M), (u64)t, (u64)u);
  const double Mh= double(M) + 0.5;
  for(u64 n= t + 1; n <= th; ++n) {
   const std::size_t j= rc(Mh, n), i= (std::size_t)n + K;
   x0[i]-= x0[j] - tk[0];
   for(std::size_t d= 1; d <= D; ++d) xs[d][i]-= (xs[d][j] - tk[d]) * pw[d];
  }
  for_each_quotient_block(M, th + 1, u, [&](std::size_t j, u64 n0, u64 n1) {
   dl[0]= x0[j] - tk[0];
   for(std::size_t d= 1; d <= D; ++d) dl[d]= (xs[d][j] - tk[d]) * pw[d];
   for(std::size_t i= (std::size_t)n0 + K, ie= (std::size_t)n1 + K; i <= ie; ++i) {
    x0[i]-= dl[0];
    for(std::size_t d= 1; d <= D; ++d) xs[d][i]-= dl[d];
   }
  });
  for(std::size_t j= t; j >= p; --j) {
   const u64 vlo= (u64)j * p, vhi= std::min<u64>(K, vlo + p - 1);
   dl[0]= x0[j] - tk[0];
   for(std::size_t d= 1; d <= D; ++d) dl[d]= (xs[d][j] - tk[d]) * pw[d];
   for(u64 v= vhi; v >= vlo; --v) {
    x0[v]-= dl[0];
    for(std::size_t d= 1; d <= D; ++d) xs[d][v]-= dl[d];
   }
  }
 }
}
// この N からは MultiplicativePrefixSums で篩う。
inline constexpr u64 LARGE= u64(1) << 25;
// 1 以上 x 以下の整数の d 乗和 S_d(x) (0 ≤ d ≤ D)。
// Σ_{i ≤ x} i(i+1)…(i+d-1) = x(x+1)…(x+d)/(d+1) から、第 1 種 Stirling 数 c_{d,j} を使って、小さい次数の分を引く。
// d + 1 で割るのは、並んだ d + 1 個の因子のうち d + 1 の倍数のものだけ。T の割り算を使わないので、どの環でも正しい。
template <class T> class IntegerPowerSums {
 std::size_t D;
 std::vector<T> c;
public:
 explicit IntegerPowerSums(std::size_t D): D(D), c((D + 1) * (D + 1)) {
  c[0]= T(1);
  for(std::size_t d= 1; d <= D; ++d)
   for(std::size_t j= 1; j <= d; ++j) c[d * (D + 1) + j]= c[(d - 1) * (D + 1) + j - 1] + c[(d - 1) * (D + 1) + j] * T(d - 1);
 }
 // r[0..D] に S_d(x) を書く。
 template <class R> [[gnu::always_inline]] void operator()(u64 x, R& r) const {
  r[0]= T(x);
  if(D >= 1) r[1]= T(x & 1 ? x : x + 1) * T((x + 1) / 2);
  for(std::size_t d= 2; d <= D; ++d) {
   const std::size_t k= (d + 1 - x % (d + 1)) % (d + 1);
   T p= T((x + k) / (d + 1));
   for(std::size_t i= 0; i <= d; ++i)
    if(i != k) p*= T(x + i);
   for(std::size_t j= 1; j < d; ++j) p-= c[d * (D + 1) + j] * r[j];
   r[d]= p;
  }
 }
};
// 次数 a から a + ND - 1 の、素数の d 乗和の表を xs に書く。ip は a + ND - 1 次以上まで求められるもの。
template <std::size_t ND, class T> void sieve_large(const MultiplicativePrefixSums& s, const IntegerPowerSums<T>& ip, std::size_t D, CumSumQuotient<T>* xs, std::size_t a) {
 using V= PrimePowerSums<T, ND>;
 const auto weight= [&](std::uint64_t p) {
  V r;
  r.v[0]= T(1);
  for(std::size_t i= 0; i < a; ++i) r.v[0]*= T(p);
  for(std::size_t i= 1; i < ND; ++i) r.v[i]= r.v[i - 1] * T(p);
  return r;
 };
 std::vector<T> tmp(D + 1);
 const auto prefix= [&](std::uint64_t x) {
  V r;
  const auto take= [&](const auto& t) {
   for(std::size_t i= 0; i < ND; ++i) r.v[i]= t[a + i];
  };
  if(D < 4) {
   std::array<T, 4> t;
   ip(x, t), take(t);
  } else ip(x, tmp), take(tmp);
  return r;
 };
 const std::vector<V> v= s.prime_prefix_sums(weight, prefix);
 const std::size_t K= xs[0].K, size= v.size();
 for(std::size_t i= 0; i < ND; ++i) {
  std::vector<T>& X= xs[i].X;
  for(std::size_t n= 1; n <= K; ++n) X[n]= v[n - 1].v[i];
  for(std::size_t n= 1; n <= size - K; ++n) X[K + n]= v[size - n].v[i];
  if(size < 2 * K) X[2 * K]= X[K];  // N / K = K のときは、K の値が 2 か所にある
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
 if(N >= sum_on_primes_internal::LARGE) return sum_on_primes_internal::sieve_large<1>(MultiplicativePrefixSums(N), sum_on_primes_internal::IntegerPowerSums<T>(k), k, &ret, k), ret;
 sum_on_primes_internal::init_power_sums(ret.X, K, N, k);
 const sum_on_primes_internal::Recip rc(K);
 if(k == 0) sum_on_primes_internal::sieve_counts(ret.X, K, N, rc);
 else {
  const std::vector<unsigned> ps= enumerate_primes((unsigned)K);
  if(k == 1) sum_on_primes_internal::sieve_powers(ret.X, K, N, ps, [](unsigned p) { return T(p); }, rc);
  else {
   const auto pw_of= [k](unsigned p) {
    T v= T(1), b= T(p);
    for(std::size_t e= k; e; e>>= 1) {
     if(e & 1) v*= b;
     b*= b;
    }
    return v;
   };
   sum_on_primes_internal::sieve_powers(ret.X, K, N, ps, pw_of, rc);
  }
 }
 return ret;
}
template <class T> std::vector<CumSumQuotient<T>> sums_of_powers_on_primes(unsigned long long N, std::size_t D) {
 assert(N < (1ull << 50));
 std::vector<CumSumQuotient<T>> ret(D + 1, CumSumQuotient<T>(N));
 if(N == 0) return ret;  // Σ_{p ≤ 0} p^d = 0。どの表も 0 のまま返す
 const std::size_t K= ret[0].K;
 if(N >= sum_on_primes_internal::LARGE) {
  const MultiplicativePrefixSums s(N);
  const sum_on_primes_internal::IntegerPowerSums<T> ip(D);
  std::size_t a= 0;
  for(; a + 4 <= D + 1; a+= 4) sum_on_primes_internal::sieve_large<4>(s, ip, D, ret.data() + a, a);
  if(D + 1 - a == 3) sum_on_primes_internal::sieve_large<3>(s, ip, D, ret.data() + a, a);
  if(D + 1 - a == 2) sum_on_primes_internal::sieve_large<2>(s, ip, D, ret.data() + a, a);
  if(D + 1 - a == 1) sum_on_primes_internal::sieve_large<1>(s, ip, D, ret.data() + a, a);
  return ret;
 }
 {
  std::vector<sum_on_primes_internal::DivConst<T>> div;
  div.reserve(D + 1);
  for(std::size_t d= 0; d <= D; ++d) div.emplace_back(d + 1);
  for(std::size_t n= 1; n <= K; ++n) {
   T prd= n;
   for(std::size_t d= 0; d <= D; ++d) {
    ret[d].X[n]= d ? div[d](prd) : prd;
    if(d < D) prd*= T(n + d + 1);
   }
  }
  for(std::size_t n= 1; n <= K; ++n) {
   const unsigned long long v= N / n;
   T prd= v;
   for(std::size_t d= 0; d <= D; ++d) {
    ret[d].X[n + K]= d ? div[d](prd) : prd;
    if(d < D) prd*= T(v + d + 1);
   }
  }
 }
 if(D >= 2) {
  std::vector<T> stir(D + 1, 0);
  stir[1]= 1;
  for(std::size_t d= 2; d <= D; stir[d++]= 1) {
   for(std::size_t j= d; --j;) stir[j]= stir[j - 1] + stir[j] * (d - 1);
   for(std::size_t j= 1; j < d; ++j)
    for(std::size_t i= 0; i < ret[d].X.size(); ++i) ret[d].X[i]-= ret[j].X[i] * stir[j];
  }
 }
 for(std::size_t d= 0; d <= D; ++d)
  for(T& x: ret[d].X) x-= T(1);
 const sum_on_primes_internal::Recip rc(K);
 if(D == 0) sum_on_primes_internal::sieve_counts(ret[0].X, K, N, rc);
 else if(D == 1) sum_on_primes_internal::sieve_pair(ret[0].X.data(), ret[1].X.data(), K, N, rc);
 else if(D == 2)
  sum_on_primes_internal::sieve_power_sums(std::array<T*, 3>{ret[0].X.data(), ret[1].X.data(), ret[2].X.data()}, K, N, rc);
 else if(D == 3)
  sum_on_primes_internal::sieve_power_sums(
      std::array<T*, 4>{ret[0].X.data(), ret[1].X.data(), ret[2].X.data(), ret[3].X.data()}, K, N, rc);
 else sum_on_primes_internal::sieve_power_sums_any(ret, K, N, rc);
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
// P が Σ_{p ≤ v} f(p, 1) のとき、乗法的な f について Σ_{n≤N} f(n) を返す。f(p, e) は e ≥ 2 でだけ呼ぶ。
template <class T, class F> T multiplicative_sum(const CumSumQuotient<T>& P, const F& f) {
 assert(P.N < (1ull << 50));
 if(P.N == 0) return T();  // Σ_{n ≤ 0} f(n) = 0
 const MultiplicativePrefixSums s(P.N);
 const std::size_t K= P.K, L= s.size() - K;
 const auto high= P.X.rbegin() + (K - L);  // ⌊N/n⌋ の昇順 (n = L, …, 1)
 if(K > 4096) return s.template split_sum<T>(std::span<const T>(P.X).subspan(1, K), std::vector<T>(high, high + L), f);
 std::vector<T> v(P.X.begin() + 1, P.X.begin() + 1 + K);
 v.insert(v.end(), high, high + L);
 return s.prefix_sum(v, f);
}
