#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/nt/quotient.hpp"
// Dirichlet 級数を、商の列 Q_N = { ⌊N/x⌋ } の上の累積和だけで持つ型。f の値は i ≤ K = ⌊√N⌋ だけ
// 差分で持てるので、CumSumQuotient と同じ並び (F(n) を n ≤ K は X[n]、n > K は X[K + N/n]) に置く。
//   DirichletSeriesQuotient<T> f(CumSumQuotient<T>(N));  // f の累積和を Q_N の上で埋めてから包む
//   f.sum(n)       // F(n) (n は Q_N の要素)
//   f * g          // Dirichlet 畳み込み h = f * g の累積和 (Q_N の上だけ)
//   f.inv()        // Dirichlet 逆元 (f(1) が 0 でないこと)
//
// DirichletSeries との違いは、√N より下の値をすべて持たず、Q_N の上だけで計算すること。DirichletSeries の
// 関数の構築子は 1..K (K は √N より大きい) の全部で f を呼ぶので、Q_N の上の累積和だけを与える Library
// Checker の dirichlet_convolution_and_prefix_sums のような問題には使えない。
//
// 畳み込みは O(N^{2/3})。F, G から f, g の i ≤ K の値を差分で戻し、ij ≤ K の組は約数の上で畳む。ij > K の組は
//  d = ⌊N/(ij)⌋ ごとの桶に配り (x = ⌊N/d⌋ の答えは下から d までの桶の和)、i ≤ N^{1/3} で j ≤ √(N/i) の組は
// 桶に入れずに残し、商の列を大きいほうから双曲線の方法 (i ≤ √x の和と j ≤ √x の和から √x の重なりを引く) で
// 数える。桶に入れた組と双曲線の重なりは、端の補正で引く。
// 逆元も同じ形で、g(i) = -1/f(1) Σ_{j≥2} f(j) g(i/j) を i ≤ K で昇順に求め、x > K では
// G(x) = (1 - Σ_{i≥2} f(i) G(⌊x/i⌋)) / f(1) を、同じ双曲線の方法と桶の補正で解く。
namespace dsq_internal {
using u64= unsigned long long;
// 積の和を溜める入れ物。T が ZMod (法つきの整数) のときは、あらかじめ val() を u32 に取り出した
// 配列の値を受けて、unsigned __int128 に足し込み、get() で 1 回だけ還元する (法 M < 2^30 なので
// 2 つの積の和は 2^61 未満で、N が u64 なら項数は 2^43 ほどなので桁あふれしない)。項ごとに val() を
// 呼ぶと和のループの重みが増えるので、写してから回す。ZMod 以外の T は T のまま和を取る。
// どちらでも口 (DirichletSeriesQuotient<T>) は同じ。
template <class T, bool = is_zmod_v<T>> struct Acc {
 T s= T();
 [[gnu::always_inline]] void add(T a, T b) { s+= a * b; }
 [[gnu::always_inline]] void add(T a, T b, T c, T d) { s+= a * b + c * d; }
 [[gnu::always_inline]] T get() const { return s; }
};
template <class T> struct Acc<T, true> {
 unsigned __int128 s= 0;  // 128 bit に溜めると、項ごとの還元とチェックが要らない
 [[gnu::always_inline]] void add(unsigned a, unsigned b) { s+= (unsigned __int128)a * b; }
 [[gnu::always_inline]] void add(unsigned a, unsigned b, unsigned c, unsigned d) {
  s+= (unsigned __int128)a * b + (unsigned __int128)c * d;
 }
 [[gnu::always_inline]] T get() const { return T((u64)(s % T::mod())); }
};
}
template <class T> struct DirichletSeriesQuotient {
 using u64= unsigned long long;
 CumSumQuotient<T> c;  // F on Q_N
 DirichletSeriesQuotient(u64 N): c(N) {}
 DirichletSeriesQuotient(const CumSumQuotient<T>& c_): c(c_) {}
 DirichletSeriesQuotient(CumSumQuotient<T>&& c_): c(std::move(c_)) {}
 // F(n)。n は Q_N の要素 (n ≤ K か、n = ⌊N/j⌋ の形)。
 [[gnu::always_inline]] T sum(u64 n) const { return c(n); }
 [[gnu::always_inline]] T sum() const { return c.sum(); }
 [[gnu::always_inline]] u64 N() const { return c.N; }
 [[gnu::always_inline]] std::size_t K() const { return c.K; }
 static u64 isqrt(u64 x) {
  u64 r= (u64)std::sqrt((double)x);
  while(r && r > x / r) --r;
  while((r + 1) <= x / (r + 1)) ++r;
  return r;
 }
 // h = f * g の累積和を Q_N の上で求める。O(N^{2/3})。
 DirichletSeriesQuotient operator*(const DirichletSeriesQuotient& r) const {
  assert(c.N == r.c.N), assert(c.K == r.c.K);
  const u64 n= c.N;
  const std::size_t K= c.K, L= (std::size_t)(n / (K + 1));
  DirichletSeriesQuotient ret(n);
  auto& X= ret.c.X;
  const auto& F= c.X;
  const auto& G= r.c.X;
  // f(i)、g(i) (i ≤ K) と、ij ≤ K の組を約数の上で畳んだ H(1..K)
  std::vector<T> fv(K + 1), gv(K + 1);
  for(std::size_t i= 1; i <= K; ++i) fv[i]= F[i] - F[i - 1], gv[i]= G[i] - G[i - 1];
  // 和のループで val() を項ごとに呼ばないよう、ZMod のときは値を u32 に写しておく。
  std::vector<unsigned> fvu, gvu, Fu, Gu;
  if constexpr(is_zmod_v<T>) {
   fvu.resize(K + 1), gvu.resize(K + 1);
   for(std::size_t i= 1; i <= K; ++i) fvu[i]= fv[i].val(), gvu[i]= gv[i].val();
   Fu.resize(F.size()), Gu.resize(G.size());
   for(std::size_t i= 0; i < F.size(); ++i) Fu[i]= F[i].val();
   for(std::size_t i= 0; i < G.size(); ++i) Gu[i]= G[i].val();
  }
  std::vector<T> hv(K + 1);
  for(std::size_t d= 1; d <= K; ++d) {
   if(fv[d] == T()) continue;
   for(std::size_t m= 1; d * m <= K; ++m) hv[d * m]+= fv[d] * gv[m];
  }
  T s= T();
  for(std::size_t v= 1; v <= K; ++v) s+= hv[v], X[v]= s;
  if(!L) return ret;
  const T f1= fv[1], g1= gv[1];
  std::vector<T> chg(L + 1);  // chg[d]: d = ⌊N/(ij)⌋ になる組の寄与
  // 桶に配る組 (i ≤ j、K < ij、j ≤ √(N/i)) と、端の補正
  for(std::size_t i= 2; i <= K; ++i) {
   const u64 m= n / i, split= isqrt(m);
   if(i > split) break;
   const T fi= fv[i], gi= gv[i];
   if(i > K / i) {
    const u64 d= m / i;
    if(1 <= d && d <= L) chg[d]+= fi * gi;
   }
   const u64 start= std::max<std::size_t>(i, K / i) + 1;
   for(u64 j= start; j <= split; ++j) {
    const u64 d= m / j;
    if(1 <= d && d <= L) chg[d]+= fi * gv[j] + fv[j] * gi;
   }
   const u64 row= m / (split + 1);
   if(1 <= row && row <= L) X[K + row]-= fi * (G[split] - G[i - 1]) + (F[split] - F[i]) * gi;
  }
  // 商の列を大きいほうから。running は x = ⌊N/d⌋ 以下の桶の寄与の累積
  T running= X[K] - (f1 * G[K] + F[K] * g1) + f1 * g1;
  for(std::size_t d= L; d; --d) {
   const u64 q= n / d, end= std::min(isqrt(q), q / (d + 1)), upper= std::min<std::size_t>(L / d, end);
   running+= chg[d];
   running+= X[K + d];
   dsq_internal::Acc<T> sum;
   for(u64 i= 2; i <= upper; ++i) {
    const std::size_t j= K + d * i;
    if constexpr(is_zmod_v<T>) sum.add(fvu[i], Gu[j], Fu[j], gvu[i]);
    else sum.add(fv[i], G[j], F[j], gv[i]);
   }
   for(u64 i= upper + 1; i <= end; ++i) {
    const std::size_t j= q / i;
    if constexpr(is_zmod_v<T>) sum.add(fvu[i], Gu[j], Fu[j], gvu[i]);
    else sum.add(fv[i], G[j], F[j], gv[i]);
   }
   T value= running - F[end] * G[end] + sum.get() + F[K + d] * g1;
   X[K + d]= value + f1 * G[K + d];
  }
  return ret;
 }
 // f の Dirichlet 逆元 g (f * g = δ) の累積和を Q_N の上で求める。f(1) ≠ 0 が前提。O(N^{2/3})。
 DirichletSeriesQuotient inv() const {
  const u64 n= c.N;
  const std::size_t K= c.K, L= (std::size_t)(n / (K + 1));
  DirichletSeriesQuotient ret(n);
  auto& X= ret.c.X;
  const auto& F= c.X;
  std::vector<T> fv(K + 1), gv(K + 1);
  for(std::size_t i= 1; i <= K; ++i) fv[i]= F[i] - F[i - 1];
  const T f1= fv[1];
  assert(f1 != T());
  const T f1inv= f1.inv();
  // g(i) = -1/f(1) Σ_{j≥2} f(j) g(i/j)。i の小さい順に、約数を i の倍数へ配って求める。
  gv[1]= f1inv;
  for(std::size_t i= 1; i <= K; ++i) {
   if(i > 1) gv[i]= -gv[i] * f1inv;
   const T w= gv[i];
   if(w == T()) continue;
   for(std::size_t j= 2, m= i + i; m <= K; ++j, m+= i) gv[m]+= w * fv[j];
  }
  T s= T();
  for(std::size_t v= 1; v <= K; ++v) s+= gv[v], X[v]= s;
  if(!L) return ret;
  const T g1= gv[1];
  // 和のループで val() を項ごとに呼ばないよう、ZMod のときは値を u32 に写しておく。
  // X[K + d] は段ごとに 1 つずつ書くので、写しも同じ所で書き換える。
  std::vector<unsigned> fvu, gvu, Fu, Xu;
  if constexpr(is_zmod_v<T>) {
   fvu.resize(K + 1), gvu.resize(K + 1);
   for(std::size_t i= 1; i <= K; ++i) fvu[i]= fv[i].val(), gvu[i]= gv[i].val();
   Fu.resize(F.size()), Xu.resize(X.size());
   for(std::size_t i= 0; i < F.size(); ++i) Fu[i]= F[i].val();
   for(std::size_t i= 0; i < X.size(); ++i) Xu[i]= X[i].val();
  }
  std::vector<T> chg(L + 1);
  for(std::size_t i= 2; i <= K; ++i) {
   const u64 m= n / i, split= isqrt(m);
   if(i > split) break;
   const T fi= fv[i], gi= gv[i];
   if(i > K / i) {
    const u64 d= m / i;
    if(1 <= d && d <= L) chg[d]+= fi * gi;
   }
   const u64 start= std::max<std::size_t>(i, K / i) + 1;
   for(u64 j= start; j <= split; ++j) {
    const u64 d= m / j;
    if(1 <= d && d <= L) chg[d]+= fi * gv[j] + fv[j] * gi;
   }
   const u64 row= m / (split + 1);
   if(1 <= row && row <= L) X[K + row]-= fi * (X[split] - X[i - 1]) + (F[split] - F[i]) * gi;
  }
  T running= -(f1 * X[K] + F[K] * g1) + f1 * g1;
  for(std::size_t d= L; d; --d) {
   const u64 q= n / d, end= std::min(isqrt(q), q / (d + 1)), upper= std::min<std::size_t>(L / d, end);
   running+= chg[d];
   running+= X[K + d];
   dsq_internal::Acc<T> sum;
   for(u64 i= 2; i <= upper; ++i) {
    const std::size_t j= K + d * i;
    if constexpr(is_zmod_v<T>) sum.add(fvu[i], Xu[j], Fu[j], gvu[i]);
    else sum.add(fv[i], X[j], F[j], gv[i]);
   }
   for(u64 i= upper + 1; i <= end; ++i) {
    const std::size_t j= q / i;
    if constexpr(is_zmod_v<T>) sum.add(fvu[i], Xu[j], Fu[j], gvu[i]);
    else sum.add(fv[i], X[j], F[j], gv[i]);
   }
   T value= running - F[end] * X[end] + sum.get() + F[K + d] * g1;
   X[K + d]= f1inv * -value;
   if constexpr(is_zmod_v<T>) Xu[K + d]= X[K + d].val();
  }
  return ret;
 }
};
