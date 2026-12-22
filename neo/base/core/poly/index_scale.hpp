#pragma once
// 列の i 番目に添字 first + i を掛ける、または割る。冪級数の微分 (x f') と積分に使う。
// SIMD を true にすると、30 bit 以下の奇数を法とする ZMod を 8 レーンで回す。ZMod の掛け算は 1 要素ずつ回るので、x64 では exp や log の時間の 1 割を占める。
#include <algorithm>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/ntt_avx2_tools.hpp"

namespace index_scale_internal {
using namespace neo_ntt_avx2_internal;
template <class K> struct lanes_mod {
 static constexpr unsigned mod= 0;
};
template <unsigned P> struct lanes_mod<ZMod<P>> {
 static constexpr unsigned mod= P % 2 && P < (1u << 30) ? P : 0;
};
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
template <unsigned P> void mul(u32* out, const u32* a, int n, unsigned first, u32 c) {
 Counter<P> k(first, c);
 for (int i= 0; i < n; i+= 8, k.next()) store<P>(out + i, n - i, vcanon<P>(vmul<P>(load<P>(a + i, n - i), k.i)));
}
// 2048 個ずつ、32 本の列に分けて前からの積を作り、逆元 1 つから後ろ向きに戻す。
template <unsigned P> void div(u32* a, int n, unsigned first) {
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
}  // namespace index_scale_internal

// out[i] = a[i] (first + i) c (0 <= i < n)。out は a と同じでもよい。
template <bool SIMD= false, class K> void mul_index(K* out, const K* a, int n, int first, K c= K(1)) {
 using namespace index_scale_internal;
 if constexpr (constexpr unsigned P= lanes_mod<K>::mod; SIMD && P) mul<P>(reinterpret_cast<u32*>(out), reinterpret_cast<const u32*>(a), n, first, u32(c.val()));
 else
  for (int i= 0; i < n; ++i) out[i]= a[i] * (K(first + i) * c);
}
// a[i] を first + i で割る (0 <= i < n)。どの添字も逆元を持つこと (first >= 1 で、first + n は法の最小の素因数以下)。
template <bool SIMD= false, class K> void div_index(K* a, int n, int first) {
 using namespace index_scale_internal;
 if constexpr (constexpr unsigned P= lanes_mod<K>::mod; SIMD && P)
  if (n >= 64) return div<P>(reinterpret_cast<u32*>(a), n, first);  // 短い列では、32 本の列をまとめる費用の方が大きい
 std::vector<K> pre(n);
 K s= K(1);
 for (int i= 0; i < n; ++i) pre[i]= s, s*= K(first + i);
 s= s.inv();
 for (int i= n; i--; s*= K(first + i)) a[i]*= s * pre[i];
}
