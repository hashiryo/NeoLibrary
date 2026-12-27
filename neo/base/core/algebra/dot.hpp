#pragma once
#include "neo/base/core/util/simd.hpp"
#include <bit>
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
// ZMod<M> の値の列 2 本の内積 dot と、片方を逆順に読む dot_rev。法 M は 1 <= M < 2^30 で、実行時に決める ZMod<0> でもよい。
// 積は 64 bit の欄に、あふれない数だけ足す。そのあと下の 32 bit と上の 32 bit に分け、別々の欄にためる。こちらは項が 2^31 個まで
// あふれないので、法での還元は、列の長さによらず最後の 2 回だけになる。
// ほかのヘッダの内積も dot_internal::sum を使う。
namespace dot_internal {
using u32= unsigned;
using u64= unsigned long long;
// MASK + 16 - r から読むと前の r 個、MASK + r から読むと後ろの r 個の欄だけが -1 になる (0 <= r <= 8)。
alignas(32) inline constexpr int MASK[24]= {0, 0, 0, 0, 0, 0, 0, 0, -1, -1, -1, -1, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0};
// Σ_{i<n} x[i] y[i]。REV なら Σ_{i<n} x[i] y[n - 1 - i]。
// K は 1 つの欄に足してよい積の数。x と y がどちらも 2M 未満なら 4、片方が M 未満なら 8、どちらも M 未満なら 16。
template <class Z, int K, bool REV= false> Z sum(const u32* x, const u32* y, std::size_t n) {
 static_assert(K == 4 || K == 8 || K == 16);
 if(n < 8) {
  u64 t= 0;
  for(std::size_t i= 0; i < n; ++i) t+= u64(K == 4 ? Z::raw(x[i]).val() : x[i]) * y[REV ? n - 1 - i : i];
  return Z(t);
 }
 const __m256i low= _mm256_set1_epi64x(0xffffffff);
 __m256i lo= _mm256_setzero_si256(), hi= lo, e= lo, o= lo;
 const auto add= [&](__m256i u, __m256i v) __attribute__((always_inline)) {
  if constexpr(REV) v= _mm256_permutevar8x32_epi32(v, _mm256_setr_epi32(7, 6, 5, 4, 3, 2, 1, 0));
  // 上の 32 bit は shuffle で下ろす。シフトだと、clang が 64 bit の掛け算に直して命令が増える。
  e= _mm256_add_epi64(e, _mm256_mul_epu32(u, v)), o= _mm256_add_epi64(o, _mm256_mul_epu32(_mm256_shuffle_epi32(u, 0xF5), _mm256_shuffle_epi32(v, 0xF5)));
 };
 const auto at= [&](std::size_t i) __attribute__((always_inline)) { add(_mm256_loadu_si256((const __m256i*)(x + i)), _mm256_loadu_si256((const __m256i*)(REV ? y + (n - 8 - i) : y + i))); };
 const auto split= [&]() __attribute__((always_inline)) {
  lo= _mm256_add_epi64(lo, _mm256_add_epi64(_mm256_and_si256(e, low), _mm256_and_si256(o, low)));
  hi= _mm256_add_epi64(hi, _mm256_add_epi64(_mm256_srli_epi64(e, 32), _mm256_srli_epi64(o, 32)));
  e= o= _mm256_setzero_si256();
 };
 std::size_t i= 0;
 for(; i + 8 * K <= n; split())
  for(int t= 0; t < K; t+= 4, i+= 32) at(i), at(i + 8), at(i + 16), at(i + 24);
 for(; i + 8 <= n; i+= 8) at(i);
 if(const int r= int(n - i)) {
  const auto part= [&](const u32* p, int off) { return _mm256_maskload_epi32((const int*)p, _mm256_loadu_si256((const __m256i*)(MASK + off))); };
  if constexpr(REV) add(part(x + i, 16 - r), part(y - (8 - r), r));
  else add(part(x + i, 16 - r), part(y + i, 16 - r));
 }
 split();
 const __m256i s= _mm256_add_epi64(_mm256_unpacklo_epi64(lo, hi), _mm256_unpackhi_epi64(lo, hi));
 const __m128i h= _mm_add_epi64(_mm256_castsi256_si128(s), _mm256_extracti128_si256(s, 1));
 return Z((u64(std::bit_cast<u32>(Z(u64(_mm_cvtsi128_si64(_mm_unpackhi_epi64(h, h)))))) << 32) + u64(_mm_cvtsi128_si64(h)));
}
template <class Z> const u32* raw(const Z* p) { return reinterpret_cast<const u32*>(p); }  // ZMod は u32 を 1 つだけ持つ
}  // namespace dot_internal
// Σ_{i<n} a[i] b[i]。
template <class Z> requires is_zmod_v<Z> Z dot(const Z* a, const Z* b, std::size_t n) { return dot_internal::sum<Z, 4>(dot_internal::raw(a), dot_internal::raw(b), n); }
template <class Z> requires is_zmod_v<Z> Z dot(const std::vector<Z>& a, const std::vector<Z>& b) {
 assert(a.size() == b.size());
 return dot(a.data(), b.data(), a.size());
}
// Σ_{i<n} a[i] b[n - 1 - i]。a と b の積の x^{n-1} の係数。
template <class Z> requires is_zmod_v<Z> Z dot_rev(const Z* a, const Z* b, std::size_t n) { return dot_internal::sum<Z, 4, true>(dot_internal::raw(a), dot_internal::raw(b), n); }
