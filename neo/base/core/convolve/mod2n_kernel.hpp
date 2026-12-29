#pragma once
// 2^N を法とする畳み込みの核の本体。いまは N = 64 だけ (unsigned long long のラップアラウンド)。
// 既定の Mod2N は mod2n.hpp にあり、このヘッダは核を受ける本体 (Mod2NKernel<Kern>) だけを置く。
// スカラーの核で回すときは、このヘッダと ntt_scalar.hpp を読んで Mod2NKernel<NttScalar> と書く。
//   c_k = Σ_{i+j=k} a_i b_j mod 2^64
// 方式: 真の整数の和 min(n,m) (2^64 - 1)^2 < min(n,m) 2^128 を覆う本数の NTT 素数 (2^30 前後) で核を回し、
// Garner の方法で 2^64 に戻す。5 本 (積は 2^149 ほど) で min(n,m) <= 2^21 まで覆える。
// 値は u64 のまま渡すので、ZMod の詰め物 (法 2^64 は ZMod の上限 2^30 を超える) は使わない。
// 核は convolve.hpp の口 (convolve_range) に載る。unsigned long long は基本型なので既定の核にはできない
// (default_kernel を引数の型から ADL で見つけられない)。使うときは convolve<Mod2NKernel<Kern>>(a, b) と核を書く。
//   auto c = convolve<Mod2NKernel<Kern>>(a, b);  // vector<unsigned long long> どうしの積 mod 2^64
// 変換の長さが 2^22 を超える形は、使える素数が足りないので Naive に回す。
#include <algorithm>
#include <cstddef>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/crt_engine.hpp"
#include "neo/base/core/convolve/naive.hpp"

template <class Kern> struct Mod2NKernel {
 using u64= unsigned long long;
 // out[k - lo] = Σ_{i+j=k} a[i] b[j] mod 2^64 (lo <= k < hi)。n >= 1、m >= 1、0 <= lo < hi <= n + m - 1。
 static void convolve_range(const u64* a, int n, const u64* b, int m, int lo, int hi, u64* out) {
  using namespace crt_internal;
  using crt_internal::u32, crt_internal::Big;  // 利用者が先に書いた同じ名前の別名や型と、あいまいにしない
  // 真の和の上界 min(n, m) 2^128 を覆う素数の本数 (変換の長さに使える、先頭からの本数の中から)。
  // 長さ 2^22 まで使える 5 本で min(n, m) <= 2^21 を覆うので、それより多くは要らない。
  constexpr int CAP= 5;
  Big bound(static_cast<u64>(std::min(n, m)));
  for (int e= 0; e < 4; ++e) bound.mul_small(1ull << 32);  // × 2^128
  const int use= std::min(CAP, usable(std::max(hi, n + m - 1 - lo)));
  int cnt= 1;
  while (cnt <= use && bound.cmp(PT.pre[cnt]) >= 0) ++cnt;
  if (cnt > use) {
   Naive::convolve_range(a, n, b, m, lo, hi, out);
   return;
  }
  const bool square= a == b && n == m;
  const std::size_t size= std::size_t(hi - lo);
  Row xa(n), xb(square ? 0 : m), rs(size * cnt);
  CrtEngine<Kern>::template each<CAP>(cnt, [&]<int T, u32 P>() {
   // x = h 2^32 + l を h (2^32 mod P) + l と見て、2P 未満に落とす。
   constexpr u32 r= u32((1ull << 32) % P), rq= shoup_quot(r, P), oq= shoup_quot(1, P);
   const auto residue= [](u64 x) {
    const u32 y= shoup_mul(u32(x >> 32), r, rq, P) + shoup_mul(u32(x), 1, oq, P);
    return std::min(y, y - 2 * P);
   };
   map_row(a, n, xa.data(), residue);
   if (!square) map_row(b, m, xb.data(), residue);
   CrtEngine<Kern>::template conv_at<P>(xa.data(), n, square ? xa.data() : xb.data(), m, lo, hi, rs.data() + size * T);
  });
  // 真の和は素数の積未満なので、桁 c_t が一意に決まる。Σ_t c_t W_t (W_t = q_0 ... q_{t-1}) を 2^64 で計算する。
  mixed_radix(rs.data(), size, cnt, hi - lo, [&](const u32 (*c)[BLOCK], int k, int len) {
   u64 acc[BLOCK]= {}, w= 1;
   for (int t= 0; t < cnt; w*= PRIMES[t++])
    for (int i= 0; i < BLOCK; ++i) acc[i]+= c[t][i] * w;
   std::copy(acc, acc + len, out + k);
  });
 }
};
