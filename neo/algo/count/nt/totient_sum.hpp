#pragma once
#include "neo/algo/count/nt/mertens.hpp"
#include "neo/base/core/nt/quotient.hpp"
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <vector>
// Φ(N) = Σ_{i≤N} φ(i) = (1 + Σ_{d≤N} μ(d) ⌊N/d⌋^2) / 2 を、Mertens 関数の床の値から求める (Θ(N^{2/3}))。R = ⌊√N⌋ として、
// d ≤ R は μ(d) を直に足し、d > R は q = ⌊N/d⌋ ごとにまとめて q^2 (M(⌊N/q⌋) - M(⌊N/(q+1)⌋)) を足す。和は __int128 で
// 丸めない。⌊N/d⌋ は (N + 1/2) (1/d) の切り捨て (N < 2^51 なら割り算と一致する)。
// Φ(N)。N < 2^50。Θ(N^{2/3}) 時間、Θ(N^{1/2}) 空間
inline unsigned __int128 totient_sum(unsigned long long N) {
 using namespace mertens_internal;
 using mertens_internal::i64, mertens_internal::u64;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
 assert(N < (1ull << 50));
 if(N == 0) return 0;
 const Table T= floor_table(N);
 const u64 R= T.R;
 __int128 S= 1;
 const double Nh= (double)N + 0.5;
 for(u64 d= 1; d <= R; ++d) {
  const u64 x= (u64)(Nh * T.rt[d]);
  S+= (__int128)(T.mu[d] * (i64)1) * ((__int128)x * x);
 }
 const u64 q1= N / (R + 1);
 for(u64 q= 1; q <= q1; ++q) S+= (__int128)(q * q) * (T.W[q] - (q < q1 ? T.W[q + 1] : (i64)T.M[R]));
 return (unsigned __int128)(S / 2);
}
namespace totient_sum_internal {
using u32= unsigned;
using u64= unsigned long long;
using u128= unsigned __int128;
// Φ(i)、1 ≤ i ≤ L の表。φ(i) を奇数だけの線形篩で篩い、同じ配列の中で累積和に直す。
inline std::vector<u64> phi_prefix(u64 L) {
 std::vector<u64> a(L + 1, 0);
 if(L == 0) return a;
 a[1]= 1;
 // 奇数 n = 2i + 1 の最小素因数 lpf[i]。i = 0 は n = 1 の分で、中身は使わない。
 const std::size_t m= (L + 1) / 2;
 std::vector<u32> lpf(m, 0), pr;
 pr.reserve(L / 8 + 16);
 for(std::size_t i= 1; i < m; ++i) {
  const u64 n= 2 * i + 1;
  if(!lpf[i]) lpf[i]= (u32)n, pr.push_back((u32)n), a[n]= n - 1;
  for(u32 p: pr) {
   const u64 v= n * p;
   if(v > L) break;
   lpf[v >> 1]= p;
   if(p == lpf[i]) {  // p | n
    a[v]= a[n] * p;
    break;
   }
   a[v]= a[n] * (p - 1);
  }
 }
 // 偶数は φ(2m) = φ(m) (m が奇数) と φ(4m) = 2 φ(2m) で前から埋まる。
 for(u64 n= 2; n <= L; n+= 2) a[n]= (n & 3) ? a[n >> 1] : a[n >> 1] * 2;
 for(u64 n= 1; n <= L; ++n) a[n]+= a[n - 1];
 return a;
}
// Φ(v) = T(v) - Σ_{d=2}^{v} Φ(⌊v/d⌋)。t には v より小さい値の Φ がすべて入っていること。
inline u128 phi_quotient(const CumSumQuotient<u128>& t, u64 v) {
 u128 s= (u128)v * (v + 1) / 2;
 for_each_quotient(v, [&](u64 q, u64 l, u64 r) {
  if(r > 1) s-= (u128)(r - l) * t.sum(q);
 });
 return s;
}
// t (N の商の列) のすべての点の Φ を埋める。pre は Φ(1..L) で、L ≤ t.N。
// Φ(q) は q ≤ L なら篩の累積和から、L < q なら phi_quotient を q の小さい順に求める。
inline void fill_table(CumSumQuotient<u128>& t, const std::vector<u64>& pre, u64 L) {
 const u64 N= t.N, K= t.K, Kd= K < L ? K : L;
 for(u64 q= 1; q <= Kd; ++q) t.X[q]= pre[q];
 if(K < L) {  // K < ⌊N/j⌋ ≤ L の商 (j ≤ K) は篩から引く
  const u64 jhi= std::min<u64>(K, N / (K + 1));
  for(u64 j= N / (L + 1) + 1; j <= jhi; ++j) t.X[K + j]= pre[N / j];
 }
 for(u64 q= Kd + 1; q <= K; ++q) t.X[q]= phi_quotient(t, q);
 // L より大きい商は ⌊N/j⌋ (j は小さい順に q が大きい)。j の大きい順に、すなわち q の小さい順に埋める。
 const u64 jlo= std::min<u64>(K, N / (L + 1));
 for(u64 j= jlo; j >= 1; --j) {
  const u64 q= N / j;
  if(q > K) t.X[K + j]= phi_quotient(t, q);
 }
}
}  // namespace totient_sum_internal
// N の商の列 {⌊N/j⌋} のすべての点の Φ を、CumSumQuotient<unsigned __int128> と同じ並び (n ≤ K = ⌊√N⌋ は X[n]、
// n > K は X[K + ⌊N/n⌋]) で返す。Φ は L = min(N, 2×10^7) まで篩い、L より上は Φ(v) = T(v) - Σ_{d≥2} Φ(⌊v/d⌋) を
// v の小さい順に商の区間の和で求める。商の値はどれも ⌊N/(jd)⌋ の形なので、必要な Φ はこの順ですべて前にある。
// 費用は篩の L と、v > L の和の Σ 2√v = O(N/√L) で、L = (2N)^{2/3} ≈ 1.6 N^{2/3} の所で最小になる。記憶が 8L byte
// なので L は 2×10^7 (160 MB) で切る。N = 2.35×10^11 で区間の数は約 2.1×10^8、記憶は 8L + 16(2⌊√N⌋ + 1) byte。
// N < 2^50。Θ(L + N/√L) 時間、Θ(L + √N) 空間
inline CumSumQuotient<unsigned __int128> totient_sum_table(unsigned long long N) {
 using namespace totient_sum_internal;
 using totient_sum_internal::u128, totient_sum_internal::u64;
 assert(N < (1ull << 50));
 CumSumQuotient<u128> ret(N);
 if(N == 0) return ret;
 const u64 L= std::min<u64>(N, 20000000);
 fill_table(ret, phi_prefix(L), L);
 return ret;
}
// 問いの列をまとめて受ける版。Φ の篩を L = min(max ns, 2×10^7) まで 1 回だけ作り、問い n の表を 1 つずつ
// f に渡す (f は const CumSumQuotient<unsigned __int128>& を 1 つ受ける)。表は 16(2√n + 1) byte あり、問いの数だけ
// 積むと記憶が問いの数に比例して増えるので、積まずに渡す。ns は昇順でなくてよい。N < 2^50。
template <class F> inline void for_each_totient_sum_table(const std::vector<unsigned long long>& ns, F f) {
 using namespace totient_sum_internal;
 using totient_sum_internal::u128, totient_sum_internal::u64;
 u64 Nmax= 0;
 for(auto n: ns) {
  assert(n < (1ull << 50));
  Nmax= std::max(Nmax, n);
 }
 const u64 L= Nmax ? std::min<u64>(Nmax, 20000000) : 0;
 const std::vector<u64> pre= L ? phi_prefix(L) : std::vector<u64>();
 for(auto n: ns) {
  CumSumQuotient<u128> t(n);
  if(n) fill_table(t, pre, std::min(n, L));
  f(t);
 }
}
