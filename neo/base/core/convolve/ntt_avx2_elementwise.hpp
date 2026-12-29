#pragma once
// 列の要素ごとの計算 (neo/base/core/poly/elementwise.hpp) の AVX2 の実装。P は 2^30 未満の奇数で、値は 2P 未満。
#include <algorithm>
#include "neo/base/core/convolve/ntt_avx2_tools.hpp"

namespace elementwise_internal {
using namespace neo_ntt_avx2_internal;
using neo_ntt_avx2_internal::u32, neo_ntt_avx2_internal::u64, neo_ntt_avx2_internal::V;  // 利用者が先に書いた同じ名前の別名や変数と、あいまいにしない
// 続いた 8 個の添字に c を掛けた値を、Montgomery の表現で持つ。
template <unsigned P> struct Counter {
 V i, step;
 explicit Counter(unsigned first, u32 c= 1): step(vsplat<P>(smont<P>(8ull * c % P))) {
  u32 t[8];
  for (int j= 0; j < 8; ++j) t[j]= smont<P>(u64(first + j) * c % P);
  i= vload<P>(t);
 }
 void next() { i= vcanon<P>(vplus<P>(i, step)); }
};
// 列の端では、足りない分を 0 で補って読み、余る分は書かない。
template <unsigned P> V load(const u32* a, int n) {
 if (n >= 8) return vload<P>(a);
 u32 t[8]= {};
 return std::copy(a, a + n, t), vload<P>(t);
}
template <unsigned P> void store(u32* a, int n, V x) {
 if (n >= 8) return vstore<P>(a, x);
 u32 t[8];
 vstore<P>(t, x), std::copy(t, t + n, a);
}
}  // namespace elementwise_internal

template <unsigned P> struct ElementwiseAvx2 {
 using V= neo_ntt_avx2_internal::V;
 using u32= unsigned;
 using u64= unsigned long long;
 static void mul(u32* out, const u32* a, int n, unsigned first, u32 c) {
  using namespace elementwise_internal;
  Counter<P> k(first, c);
  for (int i= 0; i < n; i+= 8, k.next()) store<P>(out + i, n - i, vcanon<P>(vmul<P>(load<P>(a + i, n - i), k.i)));
 }
 // a[i] を、割る数で割る (0 <= i < n)。d(j) は 8 j 番目からの 8 個の割る数で、0 でなく P 未満であること。
 // 2048 個ずつ、32 本の列に分けて前からの積を作り、逆元 1 つから後ろ向きに戻す。割る数はふつうの値でよい。Montgomery の積が掛ける 1 / R は、前からの積と後ろからの逆元で打ち消し合う。
 template <class D> static void divide(u32* a, int n, const D& d) {
  using namespace elementwise_internal;
  constexpr int B= 256;
  for (int f= 0; 8 * f < n; f+= B) {
   const int k= std::min(B, (n + 7) / 8 - f);
   V pre[B], z[4];
   std::fill(z, z + 4, vsplat<P>(1));
   for (int j= 0; j < k; ++j) pre[j]= z[j % 4], z[j % 4]= vcanon<P>(vmul<P>(z[j % 4], d(f + j)));
   u32 s[32], t[33]= {1};
   for (int j= 0; j < 4; ++j) vstore<P>(s + 8 * j, z[j]);
   for (int j= 0; j < 32; ++j) t[j + 1]= smul<P>(t[j], s[j]);
   u32 u= u32(u64(spow<P>(t[32], P - 2)) * mc<P>::r % P);
   for (int j= 32; j--;) {
    const u32 x= smul<P>(t[j], u);
    u= smul<P>(s[j], u), s[j]= x;
   }
   for (int j= 0; j < 4; ++j) z[j]= vload<P>(s + 8 * j);  // R / (列の積)
   for (int j= k; j--;) {
    const int i= 8 * (f + j);
    const V iv= vcanon<P>(vmul<P>(z[j % 4], pre[j]));  // R / 割る数
    z[j % 4]= vmul<P>(z[j % 4], d(f + j)), store<P>(a + i, n - i, vcanon<P>(vmul<P>(load<P>(a + i, n - i), iv)));
   }
  }
 }
 static void div_index(u32* a, int n, unsigned first) {
  const V lanes= _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
  divide(a, n, [&](int j) __attribute__((always_inline)) { return _mm256_add_epi32(_mm256_set1_epi32(int(first) + 8 * j), lanes); });
 }
 static void div_each(u32* a, const u32* b, int n) {
  using namespace elementwise_internal;
  u32 last[8]= {1, 1, 1, 1, 1, 1, 1, 1};  // 端で足りない分は 1 で補う
  std::copy(b + n / 8 * 8, b + n, last);
  divide(a, n, [&](int j) __attribute__((always_inline)) { return vcanon<P>(vload<P>(8 * j + 8 > n ? last : b + 8 * j)); });
 }
 static void add_sub(u32* out, int n, const u32* a, const u32* b, const u32* c) {
  using namespace elementwise_internal;
  for (int i= 0; i < n; i+= 8) {
   const auto at= [&](const u32* p) { return p ? load<P>(p + i, n - i) : _mm256_setzero_si256(); };
   store<P>(out + i, n - i, vlow<P>(vdiff<P>(vlow<P>(vplus<P>(at(a), at(b))), at(c))));
  }
 }
};
