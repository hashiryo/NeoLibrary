#pragma once
#include <cassert>
#include "neo/base/core/nt/factors.hpp"
#include "neo/base/core/nt/inv_gcd.hpp"
#include "neo/base/core/nt/is_prime.hpp"
// 素数 p (2 <= p < 2^64) を法とする乗法の位数。
//   OrderFp ord(p);
//   ord(x);              // x^k ≡ 1 (mod p) となる最小の k >= 1。x ≡ 0 なら 0
//   ord.primitive_root();// 位数 p-1 の元を 1 つ (小さい方から探す)
//
// p - 1 を Factors (constexpr の因数分解) で分解し、位数の候補 p - 1 から素因数 q を 1 つずつ落とせるか試す。
// 累乗は Montgomery (p は奇数)。constexpr で作れる。
namespace order_fp_internal {
using u64= unsigned long long;
// a^e mod m。a は m 未満。m は factors_internal::Mont。
[[gnu::always_inline]] constexpr u64 pow(const factors_internal::Mont& m, u64 a, u64 e) {
 u64 r= m.r1, b= m.mul(a, m.r2);
 for(; e; e>>= 1, b= m.mul(b, b))
  if(e & 1) r= m.mul(r, b);
 return m.mul(r, 1);
}
}
class OrderFp {
 using u64= unsigned long long;
 u64 p_;
 Factors fac_;
 factors_internal::Mont mont_;
 constexpr u64 pow_mod(u64 a, u64 e) const { return p_ == 2 ? 1 : order_fp_internal::pow(mont_, a % p_, e); }
public:
 // p は素数
 constexpr explicit OrderFp(u64 p): p_(p), fac_(p - 1), mont_(p) { assert(2 <= p && is_prime(p)); }
 // p - 1 の素因数分解。今の Library の OrderFp::factors に当たる。
 constexpr const Factors& factors() const { return fac_; }
 // x の位数。x ≡ 0 なら 0、x ≡ 1 なら 1。
 constexpr u64 operator()(u64 x) const {
  if(x%= p_; !x) return 0;
  if(x == 1) return 1;
  u64 ret= p_ - 1;
  for(auto [q, e]: fac_)
   for(int i= 0; i < e && ret % q == 0; ++i) {
    if(pow_mod(x, ret / q) != 1) break;
    ret/= q;
   }
  return ret;
 }
 // 位数 p - 1 の元を 1 つ返す (小さい方から探す)。p = 2 なら 1。
 constexpr u64 primitive_root() const {
  if(p_ == 2) return 1;
  for(u64 g= 2;; ++g)
   if((*this)(g) == p_ - 1) return g;
 }
};
