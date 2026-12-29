#pragma once
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/nt/enumerate_primes.hpp"
#include "neo/base/core/nt/factors.hpp"
#include "neo/base/core/nt/inv64.hpp"
#include "neo/base/core/nt/isqrt.hpp"
// lo ≤ x ≤ hi の全部の整数の素因数分解 (1 ≤ lo ≤ hi < 2^64)。素因数べきごとに f(i, p, e) を呼ぶ。i = x - lo で、p^e は
// x をちょうど割る。同じ x の呼び出しは p の小さい順になる (違う x の呼び出しの間の順は決まっていない)。x = 1 では呼ばない。
//   std::vector<int> d(hi - lo + 1, 1);  // 約数の個数
//   factorize_between(lo, hi, [&](std::size_t i, unsigned long long, int e) { d[i]*= e + 1; });
// √hi 以下の素数で、区画ごとに篩う。割り切れるかの判定と商は、剰余の割り算の代わりに 2 進の逆元を掛けて求める (奇数の p は、
// r p^{-1} mod 2^64 が (2^64 - 1) / p 以下ならば r を割り切り、その値が商)。最後に 1 より大きく残った数は素数。幅が √hi の
// 1/4096 より狭いときは、素数の列を作らずに 1 個ずつ Factors で分解する。
namespace factorize_between_internal {
using u64= unsigned long long;
// lo から n 個を、sq = ⌊√(lo + n - 1)⌋ 以下の素数で篩う。
template <class F> void sieve(u64 lo, u64 n, unsigned sq, F&& f) {
 const std::vector<unsigned> ps= enumerate_primes(sq);
 const std::size_t m= ps.size();
 // next: 次に割る位置 (lo から数える)。p = 2 の inv と lim は使わない。
 std::vector<u64> next(m), inv(m), lim(m);
 for(std::size_t k= 0; k < m; ++k) {
  const u64 p= ps[k];
  next[k]= lo % p ? p - lo % p : 0;
  inv[k]= inv64_internal::inv64(p), lim[k]= ~0ull / p;
 }
 // 区画は、素数の数より短くしない (区画ごとに素数の列を 1 回なめるため)。
 const u64 B= std::max<u64>(u64(1) << 16, m);
 std::vector<u64> r(std::min(n, B));
 for(u64 s= 0; s < n; s+= B) {
  const u64 w= std::min(B, n - s);
  for(u64 j= 0; j < w; ++j) r[j]= lo + s + j;
  for(std::size_t k= 0; k < m; ++k) {
   const u64 p= ps[k];
   u64 j= next[k];
   if(p == 2) {
    for(; j < s + w; j+= 2) {
     const int e= std::countr_zero(r[j - s]);
     r[j - s]>>= e, f(std::size_t(j), p, e);
    }
   } else {
    const u64 v= inv[k], l= lim[k];
    for(; j < s + w; j+= p) {
     u64 q= r[j - s] * v;
     int e= 1;
     for(u64 t; (t= q * v) <= l; q= t) ++e;
     r[j - s]= q, f(std::size_t(j), p, e);
    }
   }
   next[k]= j;
  }
  for(u64 j= 0; j < w; ++j)
   if(r[j] > 1) f(std::size_t(s + j), r[j], 1);
 }
}
}
template <class F> void factorize_between(unsigned long long lo, unsigned long long hi, F&& f) {
 assert(1 <= lo && lo <= hi);
 const unsigned long long sq= isqrt_internal::isqrt(hi), n= hi - lo + 1;
 if(n < sq >> 12) {
  for(unsigned long long i= 0; i < n; ++i)
   for(const auto& [p, e]: Factors(lo + i)) f(std::size_t(i), p, e);
  return;
 }
 factorize_between_internal::sieve(lo, n, unsigned(sq), f);
}
