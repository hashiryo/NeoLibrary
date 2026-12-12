#pragma once
#include <cassert>
#include "neo/base/core/nt/inv_gcd.hpp"
#include "neo/base/core/nt/mod64.hpp"
// n! mod p^e。n! が p^e で割り切れるとき (p の指数 v_p(n!) >= e、とくに n >= p^e) は 0 を O(log n) で返す。
// そうでないときは n < p^e で、n! = p^v × U(n)、U(n) = Π_{p∤i<=n} i × U(⌊n/p⌋) の鎖をたどる。
// Π_{p∤i<=m} i は、m が法 p^e の前半なら 1 から m までを掛け、後半なら単元の全積 G を
// m+1 から p^e-1 までの単元の積 (尾部) の逆元に掛けて出すので、法に近い n では O(p^e - n) になる。
// G は奇数の素数べきと 2、4 では -1、2^e (e >= 3) では 1。2 <= p、1 <= e、p^e < 2^63。
inline unsigned long long factorial_mod_prime_power(unsigned long long n, unsigned long long p, int e) {
 assert(p >= 2 && e >= 1);
 using u64= unsigned long long;
 using u128= unsigned __int128;
 u64 q= 1;
 for(int i= 0; i < e; ++i) {
  assert(q <= ~0ull / p);
  q*= p;
 }
 assert(q < (1ull << 63));
 u64 v= 0;  // v_p(n!)
 for(u64 d= p; d <= n;) {
  v+= n / d;
  if(d > n / p) break;
  d*= p;
 }
 if(v >= u64(e)) return 0;
 const u64 g= p == 2 && e >= 3 ? 1 : q - 1;
 // Π_{p∤i<=m} i (mod q)。0 <= m < q。
 auto unit_prefix= [&](u64 m) -> u64 {
  if(2 * m <= q) {
   u64 r= 1 % q;
   for(u64 i= 1; i <= m; ++i)
    if(i % p) r= u64(u128(r) * i % q);
   return r;
  }
  u64 tail= 1 % q;
  for(u64 i= m + 1; i < q; ++i)
   if(i % p) tail= u64(u128(tail) * i % q);
  return u64(u128(g) * inv_mod(tail, q) % q);
 };
 u64 u= 1 % q;
 for(u64 m= n; m > 0; m/= p) u= u64(u128(u) * unit_prefix(m) % q);
 return u64(u128(pow_mod(p, v, q)) * u % q);
}
