#pragma once
#include "neo/base/core/util/simd.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/util/mmap_alloc.hpp"
// i^d (0 ≤ i ≤ n) の表。0^0 = 1。T は掛け算を持つ型 (ZMod など) で、整数から作れること。
// i^d は完全乗法的なので、素数 p だけ p^d を冪で求め、奇数の合成数 m は最小の素因数 p について m^d = (m/p)^d p^d、偶数は
// (2k)^d = k^d 2^d とする。2^15 個ずつの区画で、√n 以下の奇素数で奇数だけを篩い、合成数の欄に p の番号を残す (大きい素数から
// 書くので、最後に残るのは最小の素因数)。m/p は p の 2^32 を法とする逆元を掛けて求める。
// ZMod (法が奇数) では、区画の素数を集めて 32 個ずつ AVX2 の Montgomery の積で冪を求め (8 個ずつの 4 本を並べて待ちを隠す)、
// 偶数の欄も 8 個ずつ求める。答えは区画の分だけ伸ばしながら書くので、0 で埋める手間がキャッシュの中で済む。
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
 if(d == 0) return std::vector<T>(n + 1, T(1));
 constexpr int B= 1 << 15;
 bool simd= false;  // 法が奇数の ZMod
 if constexpr(is_zmod<T>::value) simd= T::mod() & 1;
 // 奇素数 p ≤ √n。at は p の奇数倍を次に書く欄 (区画の中で何番目の奇数か)。it の 0 番は 1 で、素数の欄に掛けても値が変わらない。
 struct Item {
  u32 inv;
  T pw;
 };
 std::vector<int> ps, at;
 std::vector<Item> it(1, Item{1, T(1)});
 {
  int sq= int(std::sqrt(double(n)));
  while((long long)sq * sq > n) --sq;
  while((long long)(sq + 1) * (sq + 1) <= n) ++sq;
  std::vector<char> comp(sq + 1);
  for(int i= 3; i <= sq; i+= 2)
   if(!comp[i]) {
    u32 v= i;
    for(int k= 0; k < 4; ++k) v*= 2 - u32(i) * v;
    ps.push_back(i), at.push_back(i * i / 2), it.push_back({v, T()});
    for(long long j= (long long)i * i; j <= sq; j+= 2 * i) comp[j]= 1;
   }
 }
 const int np= int(ps.size()), H= std::min(B, n + 2) / 2;
 std::vector<std::uint16_t> id(H);
 std::vector<u32> pm(H + 32), pv;
 std::vector<T> t= alloc_internal::make_huge_reserved<T>(std::size_t(n) + 1);
 const T c2= power(T(2), d);
 for(int L= 0; L <= n; L+= B) {
  const int R= std::min(n + 1, L + B), h= (R - L) / 2;  // この区画の奇数は L + 2j + 1 (j < h)
  t.resize(R);
  std::fill(id.begin(), id.end(), std::uint16_t(0));
  for(int j= np; j--;) {
   const int p= ps[j];
   int q= at[j];
   for(; q < H; q+= p) id[q]= std::uint16_t(j + 1);
   at[j]= q - H;
  }
  int k= 0;
  for(int j= 0; j < h; ++j) pm[k]= u32(L + 2 * j + 1), k+= !id[j];
  if constexpr(is_zmod<T>::value) {
   if(simd) {
    const Mont<T> mt;
    pv.assign(pm.begin(), pm.begin() + k), pv.resize((k + 31) & ~31, 1u);
    if(T::mod() <= u32(n))
     for(u32& x: pv) x= T(x).val();
    for(int i= 0; i < k; i+= 32) pow32<T>(pv.data() + i, d, mt);
    for(int i= 0; i < k; ++i) t[pm[i]]= T::raw(pv[i]);
   }
  }
  if(!simd)
   for(int i= 0; i < k; ++i) t[pm[i]]= power(T(int(pm[i])), d);
  if(L == 0) {
   t[0]= T(0);
   for(int j= 0; j < np; ++j) it[j + 1].pw= ps[j] < R ? t[ps[j]] : power(T(ps[j]), d);
  }
  for(int j= 0; j < h; ++j) {
   const u32 m= u32(L + 2 * j + 1);
   const Item& a= it[id[j]];
   t[m]= t[m * a.inv] * a.pw;
  }
  int e= std::max(L / 2, 1);
  if constexpr(is_zmod<T>::value) {
   static_assert(std::is_standard_layout_v<T> && sizeof(T) == 4);
   if(simd) {
    for(; e < 8 && 2 * e < R; ++e) t[2 * e]= t[e] * c2;
    if(e >= 8) e= evens<T>(reinterpret_cast<u32*>(t.data()), e, R, c2, Mont<T>());
   }
  }
  for(; 2 * e < R; ++e) t[2 * e]= t[e] * c2;
 }
 return t;
}
