#pragma once
// 多項式の互除法の 1 歩 (neo/base/core/poly/poly_extgcd.hpp の EuclidStep) の AVX2 の実装。P は 2^30 未満の奇数。
#include "neo/base/core/convolve/ntt_avx2_tools.hpp"

template <unsigned P> struct EuclidAvx2 {
 using V= neo_ntt_avx2_internal::V;
 using u32= unsigned;
 // out[j] = (x u[j] + y v[j - 1] + z v[j]) / 2^32 (lo <= j < hi)。8 個ずつ求め、out も P 未満になる。
 // どの値も P 未満なので、3 つの積の和は 2^32 P に届かず、落とすのは 1 回で済む。
 static void step(u32* out, const u32* u, const u32* v, int lo, int hi, u32 x, u32 y, u32 z) {
  using namespace neo_ntt_avx2_internal;
  const V xs= vsplat<P>(x), ys= vsplat<P>(y), zs= vsplat<P>(z), pv= vsplat<P>(P), niv= vsplat<P>(mc<P>::ni);
  for (int j= lo & ~7; j < hi; j+= 8) {
   const V a= vload<P>(u + j), b= vload<P>(v + j - 1), c= vload<P>(v + j);
   V e= _mm256_add_epi64(_mm256_add_epi64(_mm256_mul_epu32(a, xs), _mm256_mul_epu32(b, ys)), _mm256_mul_epu32(c, zs));
   V o= _mm256_add_epi64(_mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(a, 32), xs), _mm256_mul_epu32(_mm256_srli_epi64(b, 32), ys)), _mm256_mul_epu32(_mm256_srli_epi64(c, 32), zs));
   e= _mm256_add_epi64(e, _mm256_mul_epu32(_mm256_mul_epu32(e, niv), pv)), o= _mm256_add_epi64(o, _mm256_mul_epu32(_mm256_mul_epu32(o, niv), pv));
   vstore<P>(out + j, vcanon<P>(_mm256_blend_epi32(_mm256_srli_epi64(e, 32), o, 0xAA)));
  }
 }
};
