#pragma once
// 多倍長整数の桁の列 (u32 を下位から並べた BASE 進) どうしの積。BigInt (10^9 進) と BinaryBigInt (2^32 進) が使う。
// 短い側が 64 桁までは素朴な積、それより長いと 3 素数の NTT (crt.hpp の Crt) で係数を求める。
// 係数の上界 min(n, m) (BASE - 1)^2 は 3 素数の積 (約 2^89.3) 未満でなければならない。2^32 進法では短い側が 2^25 桁まで覆う。
// 先に ntt_scalar.hpp を読むと Crt が CrtEngine<NttScalar> になるので、スカラーの核で回る (Codeforces の 64 KiB 用)。
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/convolve/crt.hpp"
#include "neo/base/core/util/trim.hpp"

namespace bigint_mul_internal {
using u32= unsigned;
using u64= unsigned long long;
using u128= unsigned __int128;

template <u64 BASE> std::vector<u32> mul(const std::vector<u32>& a, const std::vector<u32>& b) {
 static_assert(BASE <= (u64(1) << 32));
 const int n= int(a.size()), m= int(b.size());
 if (n == 0 || m == 0) return {};
 std::vector<u32> r(n + m);
 if (std::min(n, m) <= 64) {
  std::vector<u128> c(n + m);
  for (int i= 0; i < n; ++i)
   for (int j= 0; j < m; ++j) c[i + j]+= u128(a[i]) * b[j];
  u128 carry= 0;
  for (int i= 0; i < n + m; ++i) carry+= c[i], r[i]= u32(carry % BASE), carry/= BASE;
  assert(carry == 0);
  trim_internal::trim(r);
  return r;
 }
 using namespace crt_internal;
 const int sz= n + m - 1;
 const bool square= &a == &b;
 // 2^30 未満の桁は、どの素数でもそのまま渡せる。2^32 進法の桁は素数ごとに剰余を取る。
 constexpr bool RAW= BASE <= (u64(1) << 30);
 Row xa(RAW ? 0 : n), xb(RAW || square ? 0 : m), rs(std::size_t(3) * sz);
 Crt::template each<3>(3, [&]<int T, u32 P>() {
  const u32 *pa= a.data(), *pb= b.data();
  if constexpr (!RAW) {
   constexpr u32 oq= shoup_quot(1, P);
   const auto residue= [](u32 x) { return shoup_mul(x, 1, oq, P); };
   map_row(pa, n, xa.data(), residue), pa= xa.data();
   if (!square) map_row(pb, m, xb.data(), residue), pb= xb.data();
  }
  Crt::template conv_at<P>(pa, n, square ? pa : pb, m, 0, sz, rs.data() + std::size_t(T) * sz);
 });
 // 係数 x = c_0 + c_1 Q_0 + c_2 Q_0 Q_1 を、BASE 進の lo + hi BASE に分けて桁上げする。どちらも 2^63 未満。
 constexpr u64 Q0= PRIMES[0], W2= Q0 * PRIMES[1], WL= W2 % BASE, WH= W2 / BASE;
 u64 carry= 0;
 mixed_radix(rs.data(), std::size_t(sz), 3, sz, [&](const u32 (*c)[BLOCK], int k, int len) {
  u64 lo[BLOCK], hi[BLOCK];
  for (int i= 0; i < BLOCK; ++i) lo[i]= c[0][i] + c[1][i] * Q0 + c[2][i] * WL, hi[i]= c[2][i] * WH;
  for (int i= 0; i < len; ++i) {
   const u64 t= lo[i] + carry;
   r[k + i]= u32(t % BASE), carry= t / BASE + hi[i];
  }
 });
 r[sz]= u32(carry);
 assert(carry < BASE);
 trim_internal::trim(r);
 return r;
}
}  // namespace bigint_mul_internal
