#pragma once
// a(x) b(-x) の形の積を、変換のまま取る関数。単独の NTT の核 (ntt_common.hpp の Kernel) に足すもので、核の変換を外から使うので、どちらの核でも同じ口になる。
// 線形漸化式の第 k 項 (linear_recurrence.hpp)、多項式の根 (poly_roots.hpp)、合成 (compose.hpp) が使う。核に入れないのは、使わない道具の、1 ファイルに展開した大きさを増やさないため。
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/ntt_avx2_tools.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3,unroll-loops")
#endif

namespace ntt_graeffe_internal {
using namespace neo_ntt_avx2_internal;
// 以下、AVX2 の核の実装。Impl は核の中身で、長さは葉 (8 語のベクトル) の数で受ける。
// P - x。x <= P。
template <unsigned P> V vneg(V x) { return _mm256_sub_epi32(vsplat<P>(P), x); }
// 積の和。偶数レーンと奇数レーンを別の 64 bit に貯める。
template <unsigned P> struct sum64 {
 V e= _mm256_setzero_si256(), o= _mm256_setzero_si256();
 void add(V x, V y, bool twice= false) {
  V p= _mm256_mul_epu32(x, y), q= _mm256_mul_epu32(_mm256_srli_epi64(x, 32), _mm256_srli_epi64(y, 32));
  if (twice) p= _mm256_add_epi64(p, p), q= _mm256_add_epi64(q, q);
  e= _mm256_add_epi64(e, p), o= _mm256_add_epi64(o, q);
 }
 // R で割る。和は 8 P^2 以下で、結果は 2P 未満。
 V reduce() const {
  const V pv= vsplat<P>(P), niv= vsplat<P>(mc<P>::ni);
  const V p= _mm256_add_epi64(e, _mm256_mul_epu32(_mm256_mul_epu32(e, niv), pv)), q= _mm256_add_epi64(o, _mm256_mul_epu32(_mm256_mul_epu32(o, niv), pv));
  return vlow<P>(_mm256_blend_epi32(_mm256_srli_epi64(p, 32), q, 0xAA));
 }
};

// 以下、a(x) b(-x) の形の積。葉は x^8 - w の余りなので、x を -x に替えても同じ葉に収まる。
// 葉 2 k と 2 k + 1 の重みは w と -w なので、この 2 つを対にする。x^2 = u の多項式としては u^4 - w と u^4 + w の余りで、2 つを合わせると、長さ半分の変換の葉 k (u^8 - w^2) になる。
// 対 8 つごとに [w | 商 | s / w | 商] の 32 個。s = product_scale(m)。
template <class Impl, unsigned P> const u32* pair_table(int m) {
 static thread_local u32* table[26]= {};
 u32*& tb= table[__builtin_ctz(unsigned(m))];
 if (!tb) {
  tb= table_alloc(2 * m);
  const u32* w= Impl::template leaf_table<P>(m);
  for (int k= 0; k < m / 2; k+= 8) {
   u32* t= tb + 4 * k;
   u64 pre[9]= {1};
   for (int i= 0; i < 8; ++i) t[i]= w[2 * (k + i)], pre[i + 1]= pre[i] * t[i] % P;
   u64 inv= u64(spow<P>(u32(pre[8]), P - 2)) * product_scale<P>(m) % P;
   for (int i= 8; i--;) t[16 + i]= u32(inv * pre[i] % P), inv= inv * t[i] % P;
   table_quot<P>(t + 8, t, 8), table_quot<P>(t + 24, t + 16, 8);
  }
 }
 return tb;
}
// 対 k, ..., k + 7 の片側を読み、r[j] のレーン i を、i 番目の葉の x^j の係数にする。値は P 未満。
// flip なら x を -x に替える。
template <unsigned P, bool flip> void load_pairs(const u32* d, int k, int side, V* r) {
#pragma GCC unroll 8
 for (int i= 0; i < 8; ++i) r[i]= vcanon<P>(vload<P>(d + 8 * (2 * (k + i) + side)));
 transpose8<P>(r);
 if constexpr (flip)
#pragma GCC unroll 4
  for (int j= 1; j < 8; j+= 2) r[j]= vneg<P>(r[j]);
}
// dst(x^2) x^par = a(x) b(-x) の、次数の偶奇が par の部分。a と b は葉 m 個、dst は葉 m / 2 個で、dst は a や b と同じでもよい。
// square は a = b の印で、対称な項をまとめる。
template <class Impl, unsigned P, int par, bool square> void graeffe(u32* dst, const u32* a, const u32* b, int m) {
 const factor s= splat<P>(product_scale<P>(m));
 for (int k= 0; k < m / 2; k+= 8) {
  const u32* t= pair_table<Impl, P>(m) + 4 * k;
  const factor w= {vload<P>(t), vload<P>(t + 8)}, c= {vload<P>(t + 16), vload<P>(t + 24)};
  V v[2][4];
  for (int side= 0; side < 2; ++side) {
   V x[8], y[8], wy[8];
   load_pairs<P, false>(a, k, side, x);
   load_pairs<P, true>(b, k, side, y);
#pragma GCC unroll 8
   for (int j= square ? 4 : 1 + par; j < 8; ++j) wy[j]= vcanon<P>(vscale<P, true>(y[j], w)), wy[j]= side ? vneg<P>(wy[j]) : wy[j];
#pragma GCC unroll 4
   for (int r= 0; r < 4; ++r) {
    const int d= 2 * r + par;
    sum64<P> z;
#pragma GCC unroll 8
    for (int i= 0; i < 8; ++i) {
     const int j= (d - i) & 7;
     if (!square || i <= j) z.add(x[i], i <= d ? y[j] : wy[j], square && i < j);
    }
    v[side][r]= z.reduce();
   }
  }
  V r[8];
#pragma GCC unroll 4
  for (int i= 0; i < 4; ++i) r[i]= vscale<P>(vplus<P>(v[0][i], v[1][i]), s), r[i + 4]= vscale<P, true>(vdiff<P>(v[0][i], v[1][i]), c);
  transpose8<P>(r);
#pragma GCC unroll 8
  for (int i= 0; i < 8; ++i) vstore<P>(dst + 8 * (k + i), r[i]);
 }
}
// dst(x) = p(x^2) q(-x)。p は葉 m / 2 個、q と dst は葉 m 個で、dst は q と同じでもよい。
template <class Impl, unsigned P> void graeffe_up(u32* dst, const u32* p, const u32* q, int m) {
 const factor s= splat<P>(product_scale<P>(m));
 for (int k= 0; k < m / 2; k+= 8) {
  const u32* t= pair_table<Impl, P>(m) + 4 * k;
  const factor w= {vload<P>(t), vload<P>(t + 8)};
  // p の葉は u^8 - w^2 の余りなので、u^4 = ±w を入れて 4 次に下げる。
  V f[8];
#pragma GCC unroll 8
  for (int i= 0; i < 8; ++i) f[i]= vload<P>(p + 8 * (k + i));
  transpose8<P>(f);
#pragma GCC unroll 4
  for (int i= 4; i < 8; ++i) f[i]= vscale<P, true>(f[i], w);
  for (int side= 0; side < 2; ++side) {
   V x[4], wx[4], y[8], r[8];
   load_pairs<P, true>(q, k, side, y);
#pragma GCC unroll 4
   for (int i= 0; i < 4; ++i) {
    x[i]= vcanon<P>(vscale<P>(side ? vdiff<P>(f[i], f[i + 4]) : vplus<P>(f[i], f[i + 4]), s));
    wx[i]= vcanon<P>(vscale<P, true>(x[i], w)), wx[i]= side ? vneg<P>(wx[i]) : wx[i];
   }
#pragma GCC unroll 8
   for (int d= 0; d < 8; ++d) {
    sum64<P> z;
#pragma GCC unroll 4
    for (int i= 0; i < 4; ++i) z.add(2 * i <= d ? x[i] : wx[i], y[(d - 2 * i) & 7]);
    r[d]= z.reduce();
   }
   transpose8<P>(r);
#pragma GCC unroll 8
   for (int i= 0; i < 8; ++i) vstore<P>(dst + 8 * (2 * (k + i) + side), r[i]);
  }
 }
}
}  // namespace ntt_graeffe_internal

template <class Kern> struct NttGraeffe {
 using Impl= typename Kern::impl;
 static constexpr int LANES= Kern::LANES;
 // a(x) b(-x) から次数の偶奇が par の項だけを取り、x^par で割って x^2 を x に替えたもの。a と b は長さ l、dst は長さ l / 2 の変換で、dst は a や b と同じでもよい。
 template <int par, unsigned P> static void graeffe(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l) {
  check<P>(l);
  if constexpr (LANES == 8) {
   if (par == 0 && a == b) ntt_graeffe_internal::graeffe<Impl, P, 0, true>(Impl::words(dst), Impl::words(a), Impl::words(a), l / 8);
   else ntt_graeffe_internal::graeffe<Impl, P, par, false>(Impl::words(dst), Impl::words(a), Impl::words(b), l / 8);
  } else {
   // 1 / (2 z)。z は対の評価点で、偶数次だけのときは 1 / 2。どちらも、積の結果に掛ける 1 / (l / 2) を込めておく。
   static thread_local std::vector<ZMod<P>> table[30];
   auto& t= table[__builtin_ctz(unsigned(l))];
   const ZMod<P> half= ZMod<P>(l).inv();
   if (par && t.empty()) {
    t.assign(l / 2, half);
    for (int n= 1; n < l / 2; n*= 2) {
     const auto w= ntt_internal::pow_mod(Impl::template unity_root<P>(l, true), l / (4 * n)).fixed();
     for (int i= n; i < 2 * n; ++i) t[i]= t[i - n] * w;
    }
   }
   for (int k= 0; k < l / 2; ++k) {
    const ZMod<P> x= a[2 * k] * b[2 * k + 1], y= a[2 * k + 1] * b[2 * k];
    dst[k]= par ? (x - y) * t[k] : (x + y) * half;
   }
  }
 }
 // dst(x) = p(x^2) q(-x)。p は長さ l / 2、q と dst は長さ l の変換で、dst は q と同じでもよい。
 template <unsigned P> static void graeffe_up(ZMod<P>* dst, const ZMod<P>* p, const ZMod<P>* q, int l) {
  check<P>(l);
  if constexpr (LANES == 8) ntt_graeffe_internal::graeffe_up<Impl, P>(Impl::words(dst), Impl::words(p), Impl::words(q), l / 8);
  else {
   const auto c= ZMod<P>(l).inv().fixed();
   for (int k= 0; k < l / 2; ++k) {
    const ZMod<P> x= q[2 * k], y= q[2 * k + 1], r= p[k] * c;
    dst[2 * k]= r * y, dst[2 * k + 1]= r * x;
   }
  }
 }
private:
 // l は 2 の冪で、128 以上、P - 1 を割る。
 template <unsigned P> static void check([[maybe_unused]] int l) { assert(l >= 128 && (l & (l - 1)) == 0 && (P - 1) % unsigned(l) == 0); }
};

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
