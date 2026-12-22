#pragma once
// 列の要素ごとの計算 (neo/base/core/poly/elementwise.hpp) の AVX2 の実装。P は 2^30 未満の奇数で、値は 2P 未満。
#include <algorithm>
#include "neo/base/core/convolve/ntt_avx2_tools.hpp"

namespace elementwise_internal {
using namespace neo_ntt_avx2_internal;
// 続いた 8 個の添字に c を掛けた値を、Montgomery の表現で持つ。
template <unsigned P> struct Counter {
 V i, step;
 explicit Counter(unsigned first, u32 c= 1): step(vsplat<P>(smont<P>(8ull * c % P))) {
  u32 t[8];
  for (int j= 0; j < 8; ++j) t[j]= smont<P>(u64(first + j) * c % P);
  i= vload<P>(t);
 }
 void next() { i= vcanon<P>(vplus<P>(i, step)); }
 void prev() { i= vcanon<P>(vplus<P>(i, _mm256_sub_epi32(vsplat<P>(P), step))); }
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
 // 2048 個ずつ、32 本の列に分けて前からの積を作り、逆元 1 つから後ろ向きに戻す。
 static void div(u32* a, int n, unsigned first) {
  using namespace elementwise_internal;
  constexpr int B= 256;
  Counter<P> c(first);
  for (; n > 0; n-= 8 * B, a+= 8 * B) {
   const int k= std::min(B, (n + 7) / 8);
   V pre[B], z[4];
   std::fill(z, z + 4, vsplat<P>(1));
   for (int j= 0; j < k; ++j, c.next()) pre[j]= z[j % 4], z[j % 4]= vcanon<P>(vmul<P>(z[j % 4], c.i));
   u32 s[32], t[33]= {1};
   for (int j= 0; j < 4; ++j) vstore<P>(s + 8 * j, z[j]);
   for (int j= 0; j < 32; ++j) t[j + 1]= smul<P>(t[j], s[j]);
   u32 u= u32(u64(spow<P>(t[32], P - 2)) * mc<P>::r2 % P);
   for (int j= 32; j--;) {
    const u32 x= smul<P>(t[j], u);
    u= smul<P>(s[j], u), s[j]= x;
   }
   for (int j= 0; j < 4; ++j) z[j]= vload<P>(s + 8 * j);  // R^2 / (列の積)
   const V end= c.i;
   for (int j= k; j--;) {
    c.prev();
    const V iv= vcanon<P>(vmul<P>(z[j % 4], pre[j]));  // R / 添字
    z[j % 4]= vmul<P>(z[j % 4], c.i), store<P>(a + 8 * j, n - 8 * j, vcanon<P>(vmul<P>(load<P>(a + 8 * j, n - 8 * j), iv)));
   }
   c.i= end;
  }
 }
 static void add_sub(u32* out, int n, const u32* a, const u32* b, const u32* c) {
  using namespace elementwise_internal;
  for (int i= 0; i < n; i+= 8) {
   const auto at= [&](const u32* p) { return p ? load<P>(p + i, n - i) : _mm256_setzero_si256(); };
   store<P>(out + i, n - i, vlow<P>(vdiff<P>(vlow<P>(vplus<P>(at(a), at(b))), at(c))));
  }
 }
};
