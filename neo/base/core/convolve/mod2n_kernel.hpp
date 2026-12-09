#pragma once
// 2^N を法とする畳み込みの核の本体。いまは N = 64 だけ (unsigned long long のラップアラウンド)。
// 既定の Mod2N は mod2n.hpp にあり、このヘッダは核を受ける本体 (Mod2NKernel<Kern>) だけを置く。
// スカラーの核で回すときは、このヘッダと ntt_scalar.hpp を読んで Mod2NKernel<NttScalar> と書く。
//   c_k = Σ_{i+j=k} a_i b_j mod 2^64
// 方式: 真の整数の和 min(n,m) (2^64 - 1)^2 < min(n,m) 2^128 を覆う本数の NTT 素数 (2^30 前後) で核を回し、
// Garner の方法で 2^64 に戻す。min(n,m) <= 2^19 (ライブラリの約束は長さ 2^20 まで) なら 5 本 (積は 2^149 ほど) で覆える。
// 値は u64 のまま渡すので、ZMod の詰め物 (法 2^64 は ZMod の上限 2^30 を超える) は使わない。
// 核は convolve.hpp の口 (convolve_range) に載る。unsigned long long は基本型なので既定の核にはできない
// (default_kernel を引数の型から ADL で見つけられない)。使うときは convolve<Mod2NKernel<Kern>>(a, b) と核を書く。
//   auto c = convolve<Mod2NKernel<Kern>>(a, b);  // vector<unsigned long long> どうしの積 mod 2^64
// 長さが 2^20 を超える形は、素数が足りないか変換が組めないので Naive に落ちる。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/crt_engine.hpp"
#include "neo/base/core/convolve/naive.hpp"

template <class Kern> struct Mod2NKernel {
 using u64= unsigned long long;
 // out[k - lo] = Σ_{i+j=k} a[i] b[j] mod 2^64 (lo <= k < hi)。n >= 1、m >= 1、0 <= lo < hi <= n + m - 1。
 static void convolve_range(const u64* a, int n, const u64* b, int m, int lo, int hi, u64* out) {
  using namespace crt_internal;
  if (lo >= hi) return;
  const int sz= n + m - 1;
  // 真の和の上界 min(n, m) 2^128 を覆う素数の本数 (変換の長さに使える、先頭からの本数の中から)。
  Big bound(static_cast<u64>(std::min(n, m)));
  for (int e= 0; e < 4; ++e) bound.mul_small(1ull << 32);  // × 2^128
  const int use= usable(sz);
  int cnt= 0;
  for (int t= 1; t <= use; ++t)
   if (bound.cmp(PT.pre[t]) < 0) {
    cnt= t;
    break;
   }
  if (cnt == 0) {
   Naive::convolve_range(a, n, b, m, lo, hi, out);
   return;
  }
  std::vector<u32> xa(n), xb(m), rs(std::size_t(cnt) * sz);
  for (int t= 0; t < cnt; ++t) {
   const u32 q= PRIMES[t];
   for (int i= 0; i < n; ++i) xa[i]= u32(a[i] % q);
   for (int i= 0; i < m; ++i) xb[i]= u32(b[i] % q);
   CrtEngine<Kern>::conv_at(t, xa.data(), n, xb.data(), m, sz, rs.data() + std::size_t(t) * sz);
  }
  // Garner: x = Σ_t c_t W_t (W_t = q_0 ... q_{t-1}) を 2^64 で計算する。真の和は Π q_t 未満なので一意。
  u32 r[MAX_PRIMES], c[MAX_PRIMES];
  for (int k= lo; k < hi; ++k) {
   for (int t= 0; t < cnt; ++t) r[t]= rs[std::size_t(t) * sz + k];
   c[0]= r[0];
   u64 x= r[0], w= 1;
   for (int t= 1; t < cnt; ++t) {
    const u32 q= PRIMES[t];
    u64 xq= 0;
    for (int s= 0; s < t; ++s) xq= (xq + u64(c[s]) * GT.wm[t][s]) % q;
    c[t]= u32((u64(r[t]) + q - xq) % q * GT.iw[t] % q);
    w*= PRIMES[t - 1];  // W_t (2^64 の剰余)
    x+= c[t] * w;
   }
   out[k - lo]= x;
  }
 }
};

