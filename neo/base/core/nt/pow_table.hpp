#pragma once
#include "neo/base/core/util/simd.hpp"
#include <algorithm>
#include <cstddef>
#include <type_traits>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/nt/multiplicative_table.hpp"
#include "neo/base/core/util/mmap_alloc.hpp"
// i^d (0 ≤ i ≤ n) の表。0^0 = 1。T は掛け算を持つ型 (ZMod など) で、整数から作れること。
// i^d は完全乗法的なので、素数 p だけ p^d を冪で求めて積で配る (completely_multiplicative_table と同じ篩)。ZMod (法が奇数) では、
// 区画の素数を集めて 32 個ずつ AVX2 の Montgomery の積で冪を求め (8 個ずつの 4 本を並べて待ちを隠す)、偶数の欄 (2k)^d = k^d 2^d も
// 8 個ずつ求める。
namespace pow_table_internal {
using u32= unsigned;
using u64= unsigned long long;
// 型が ZMod かの判定は neo/base/core/algebra/ZMod.hpp。使う場所の名前は変えない。
using ::is_zmod;
// 法 M (奇数) の Montgomery の積 a b 2^{-32} mod M を 8 個ずつ (a b < 2^32 M なら 2M 未満)。R1 = 2^32 mod M、R2 = R1^2。
template <class Z> struct Mont {
 __m256i mv, mi;
 u32 R1, R2;
 Mont(): mv(_mm256_set1_epi32(Z::mod())) {
  const u32 M= Z::mod();
  u32 x= M;
  for(int i= 0; i < 5; ++i) x*= 2 - M * x;
  mi= _mm256_set1_epi32(-x), R1= Z(u64(1) << 32).val(), R2= (Z::raw(R1) * Z::raw(R1)).val();
 }
 [[gnu::always_inline]] __m256i mul(__m256i a, __m256i b) const {
  const __m256i te= _mm256_mul_epu32(a, b), to= _mm256_mul_epu32(_mm256_srli_epi64(a, 32), _mm256_srli_epi64(b, 32));
  const __m256i ue= _mm256_add_epi64(te, _mm256_mul_epu32(_mm256_mul_epu32(te, mi), mv));
  const __m256i uo= _mm256_add_epi64(to, _mm256_mul_epu32(_mm256_mul_epu32(to, mi), mv));
  return _mm256_blend_epi32(_mm256_srli_epi64(ue, 32), uo, 0b10101010);
 }
 [[gnu::always_inline]] __m256i red(__m256i x) const { return _mm256_min_epu32(x, _mm256_sub_epi32(x, mv)); }
};
// x[0..32) (M 未満) を d 乗する (M 未満で書く)。
template <class Z> void pow32(u32* x, u64 d, const Mont<Z>& mt) {
 __m256i b[4], r[4];
 const __m256i r2= _mm256_set1_epi32(mt.R2), one= _mm256_set1_epi32(1);
 for(int q= 0; q < 4; ++q) r[q]= b[q]= mt.mul(_mm256_loadu_si256((const __m256i*)(x + 8 * q)), r2);
 for(int i= 62 - __builtin_clzll(d); i >= 0; --i) {
  for(int q= 0; q < 4; ++q) r[q]= mt.mul(r[q], r[q]);
  if(d >> i & 1)
   for(int q= 0; q < 4; ++q) r[q]= mt.mul(r[q], b[q]);
 }
 for(int q= 0; q < 4; ++q) _mm256_storeu_si256((__m256i*)(x + 8 * q), mt.red(mt.mul(r[q], one)));
}
template <class T> T power(T b, u64 e) {
 T r(1);
 for(; e; e>>= 1, b*= b)
  if(e & 1) r*= b;
 return r;
}
// t[2k] = t[k] c (k0 ≤ k、2k < R) を 8 個ずつ。奇数の欄は書いてあるとする。k0 ≥ 8。残りの始まりの k を返す。
template <class Z> int evens(u32* t, int k, int R, Z c, const Mont<Z>& mt) {
 const __m256i c8= _mm256_set1_epi32((c * Z::raw(mt.R1)).val());
 for(; 2 * k + 16 <= R; k+= 8) {
  const __m256i v= mt.red(mt.mul(_mm256_loadu_si256((const __m256i*)(t + k)), c8));
  __m256i *p= (__m256i*)(t + 2 * k);
  _mm256_storeu_si256(p, _mm256_blend_epi32(_mm256_loadu_si256(p), _mm256_cvtepu32_epi64(_mm256_castsi256_si128(v)), 0b01010101));
  _mm256_storeu_si256(p + 1, _mm256_blend_epi32(_mm256_loadu_si256(p + 1), _mm256_cvtepu32_epi64(_mm256_extracti128_si256(v, 1)), 0b01010101));
 }
 return k;
}
}  // namespace pow_table_internal
template <class T> std::vector<T> pow_table(int n, unsigned long long d) {
 using namespace pow_table_internal;
 using pow_table_internal::u32;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
 if(d == 0) return std::vector<T>(n + 1, T(1));
 const auto f= [d](int p, int) { return power(T(p), d); };
 if constexpr(is_zmod<T>::value) {
  static_assert(std::is_standard_layout_v<T> && sizeof(T) == 4);
  if(T::mod() & 1) {
   using multiplicative_table_internal::B, multiplicative_table_internal::Item;
   const Mont<T> mt;
   std::vector<T> ret= alloc_internal::make_huge_reserved<T>(std::size_t(n) + 1);
   multiplicative_table_internal::OddSieve<false> s(n);
   std::vector<u32> x;
   std::vector<int> big(s.id.size());
   // x[0..k) を d 乗する。
   const auto powers= [&](int k) {
    if(T::mod() <= u32(n))
     for(u32& v: x) v= T(v).val();
    x.resize((k + 31) & ~31, 1u);
    for(int i= 0; i < k; i+= 32) pow32<T>(x.data() + i, d, mt);
   };
   const int m= int(s.ps.size());
   for(const auto& q: s.ps) x.push_back(u32(q.p));
   powers(m);
   std::vector<Item<T>> it(m);
   for(int i= 0; i < m; ++i) it[i]= {s.ps[i].inv, T::raw(x[i])};
   const T c= power(T(2), d);
   for(int L= 0; L <= n; L+= B) {
    const int R= std::min(n + 1, L + B), h= (R - L) / 2;
    ret.resize(R), s.next();
    int k= 0;
    for(int j= 0; j < h; ++j) big[k]= L + 2 * j + 1, k+= !s.id[j];
    x.assign(big.begin(), big.begin() + k), powers(k);
    for(int i= 0; i < k; ++i) ret[big[i]]= T::raw(x[i]);
    if(!L) ret[0]= T(0);
    multiplicative_table_internal::odds(ret.data(), L, h, s.id.data(), it.data());
    int e= std::max(L / 2, 1);
    for(; e < 8 && 2 * e < R; ++e) ret[2 * e]= ret[e] * c;
    if(e >= 8) e= evens<T>(reinterpret_cast<u32*>(ret.data()), e, R, c, mt);
    for(; 2 * e < R; ++e) ret[2 * e]= ret[e] * c;
   }
   return ret;
  }
 }
 std::vector<T> ret= completely_multiplicative_table<T>(n, f);
 ret[0]= T(0);
 return ret;
}
