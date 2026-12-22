#pragma once
// 積の結果をまた掛けていく計算 (部分積の木など) のために、単独の NTT の核 (ntt_common.hpp の Kernel) に足す関数。核の変換を外から使うので、どちらの核でも同じ口になる。
// 核に入れないのは、使わない道具の、1 ファイルに展開した大きさを増やさないため。
//   doubling と halving: 長さ 2 l の変換は、前半が x^l - 1 で、後半が x^l + 1 で割った余りの変換になっている。長さ l の積の結果から長さ 2 l の変換を作るときと、その転置で長さ 2 l の積の結果から
//   上半分の係数の変換を作るときは、片方の半分だけを係数に戻して作り直せばよく、変換の計算が inverse と forward を続けるときの 2/3 で済む。
//   mul と range の W: 核の LANES (AVX2 なら 8) 本の多項式を並べて (i 次の係数を LANES 個続けて) 置いた列は、核のどの変換でも LANES 本を同時に変換できる。長さ l は、係数の数の LANES 倍で渡す。
//   積だけは並べ方で変わるので、並べたときは W を LANES に、ふつうの列なら 1 にする。
#include <algorithm>
#include <cassert>
#include "neo/base/core/convolve/ntt_avx2_tools.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3,unroll-loops")
#endif

namespace ntt_tree_internal {
using namespace neo_ntt_avx2_internal;
// 以下、AVX2 の核の実装。Impl は核の中身で、長さは 8 語のベクトルの数で受ける。
// 長さ 2 nv の変換の、いちばん上の基数 4 の段のうち、後ろ半分に関わる所だけ (inv ならその逆)。残りは、前半と後半の nv / 2 ベクトルずつの変換になる。
template <class Impl, unsigned P, bool inv> void upper_stage(u32* dst, const u32* src, int nv) {
 const int h= nv >> 1;
 const u32* t= h > 1 ? Impl::template stage_table<P>(2 * nv, inv) : nullptr;
 const factor im= splat<P>(Impl::template unity_root<P>(4, inv));
#pragma GCC unroll 2
 for (int j= 0; j < h; ++j) {
  const auto twist= [&](V x, int k) { return h > 1 ? vscale<P>(x, splat<P>(t[(k - 1) * h + j], t[(k + 2) * h + j])) : vlow<P>(x); };
  const V x= vload<P>(src + 8 * j), y= vload<P>(src + 8 * (j + h));
  if constexpr (!inv) {
   const V e= vscale<P>(y, im);
   vstore<P>(dst + 8 * j, twist(vplus<P>(x, e), 2)), vstore<P>(dst + 8 * (j + h), twist(vdiff<P>(x, e), 3));
  } else {
   const V a= twist(x, 2), b= twist(y, 3);
   vstore<P>(dst + 8 * j, vlow<P>(vplus<P>(a, b))), vstore<P>(dst + 8 * (j + h), vscale<P>(vdiff<P>(a, b), im));
  }
 }
}
// dst = src c - sub (sub が null なら引かない)。
template <unsigned P> void scale_sub(u32* dst, const u32* src, u32 c, const u32* sub, int nv) {
 const factor f= splat<P>(c);
 for (int i= 0; i < 8 * nv; i+= 8) {
  V x= vscale<P>(vload<P>(src + i), f);
  if (sub) x= vlow<P>(vdiff<P>(x, vload<P>(sub + i)));
  vstore<P>(dst + i, x);
 }
}
// dst = a b / nv。add なら足す。積は Montgomery で落とすので、R を掛けて戻す。
template <unsigned P, bool add> void lane_mul(u32* dst, const u32* a, const u32* b, int nv) {
 const factor c= splat<P>(u32(u64(mc<P>::r) * inv_n_scalar<P>(nv) % P));
 for (int i= 0; i < 8 * nv; i+= 8) {
  V r= vscale<P>(vmul<P>(vload<P>(a + i), vcanon<P>(vload<P>(b + i))), c);
  if constexpr (add) r= vlow<P>(vplus<P>(vload<P>(dst + i), r));
  vstore<P>(dst + i, r);
 }
}
// 係数どうしの積の lo 次から hi - 1 次を、学校式で求める。n と m は lane_max 以下。
// 出力 4 個ずつを、偶数レーンと奇数レーンに分けた 64 bit の 8 本に貯める。8 項ごとに 2^32 の位を畳めば溢れない。
constexpr int lane_max= 64;
template <unsigned P> void lane_range(const u32* a, int n, const u32* b, int m, int lo, int hi, u32* out) {
 V x[2 * lane_max], y[2 * lane_max + 12];  // 奇数レーンは、前もって偶数レーンに寄せておく
 const V zero= _mm256_setzero_si256(), pv= vsplat<P>(P), niv= vsplat<P>(mc<P>::ni), rv= vsplat<P>(mc<P>::r);
 const factor c= splat<P>(mc<P>::r);
 for (int i= 0; i < n; ++i) x[2 * i]= vcanon<P>(vload<P>(a + 8 * i)), x[2 * i + 1]= _mm256_srli_epi64(x[2 * i], 32);
 for (int i= 0; i < 6; ++i) y[i]= y[2 * m + 6 + i]= zero;  // 前後の 0 で、4 個の出力の端の添字を調べずに済ませる
 for (int i= 0; i < m; ++i) y[2 * i + 6]= vcanon<P>(vload<P>(b + 8 * i)), y[2 * i + 7]= _mm256_srli_epi64(y[2 * i + 6], 32);
 for (int k= lo; k < hi; k+= 4) {
  V s[8]= {zero, zero, zero, zero, zero, zero, zero, zero};
  const int last= std::min(n - 1, k + 3);
  for (int i= std::max(0, k - m + 1); i <= last;) {
   for (const int e= std::min(last + 1, i + 8); i < e; ++i) {
    const V *p= y + 6 + 2 * (k - i), u= x[2 * i], v= x[2 * i + 1];
#pragma GCC unroll 4
    for (int j= 0; j < 4; ++j) s[2 * j]= _mm256_add_epi64(s[2 * j], _mm256_mul_epu32(u, p[2 * j])), s[2 * j + 1]= _mm256_add_epi64(s[2 * j + 1], _mm256_mul_epu32(v, p[2 * j + 1]));
   }
   if (i <= last)
#pragma GCC unroll 8
    for (V& z : s) z= _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(z, 32), rv), _mm256_blend_epi32(z, zero, 0xAA));
  }
#pragma GCC unroll 8
  for (V& z : s) z= _mm256_add_epi64(z, _mm256_mul_epu32(_mm256_mul_epu32(z, niv), pv));
  for (int j= 0; j < std::min(4, hi - k); ++j) vstore<P>(out + 8 * (k - lo + j), vscale<P>(_mm256_blend_epi32(_mm256_srli_epi64(s[2 * j], 32), s[2 * j + 1], 0xAA), c));
 }
}
}  // namespace ntt_tree_internal

template <class Kern> struct NttTree {
 using Impl= typename Kern::impl;
 static constexpr int LANES= Kern::LANES;
 // dst = a b。add なら dst += a b。dst は a や b と同じでもよい。
 template <int W= 1, bool add= false, unsigned P> static void mul(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l) {
  static_assert(W == 1 || W == LANES);
  if constexpr (W == 1) Kern::template mul<add>(dst, a, b, l);
  else ntt_tree_internal::lane_mul<P, add>(Impl::words(dst), Impl::words(a), Impl::words(b), l / 8);
 }
 // 係数どうしの積の lo 次から hi - 1 次 (0 <= lo < hi <= n + m - 1)。W が 1 なら Kern::convolve_range と同じ。
 // LANES なら LANES 本それぞれの積で、学校式なので短い多項式に使う。a は n 項、b は m 項で、どちらも 64 項以下。out は a や b と重ならないこと。
 template <int W, unsigned P> static void range(const ZMod<P>* a, int n, const ZMod<P>* b, int m, int lo, int hi, ZMod<P>* out) {
  static_assert(W == 1 || W == LANES);
  if constexpr (W == 1) Kern::convolve_range(a, n, b, m, lo, hi, out);
  else assert(n <= 64 && m <= 64), ntt_tree_internal::lane_range<P>(Impl::words(a), n, Impl::words(b), m, lo, hi, Impl::words(out));
 }
 // 積の結果 src を、forward の結果と同じ倍率に直して dst に置く。sub があれば、さらに引く。dst は src と同じでもよい。
 template <unsigned P> static void lift(ZMod<P>* dst, const ZMod<P>* src, int l, const ZMod<P>* sub= nullptr) {
  if constexpr (LANES == 8) ntt_tree_internal::scale_sub<P>(Impl::words(dst), Impl::words(src), u32(l / 8), sub ? Impl::words(sub) : nullptr, l / 8);
  else {
   const auto c= ZMod<P>(l).fixed();
   for (int i= 0; i < l; ++i) dst[i]= sub ? src[i] * c - sub[i] : src[i] * c;
  }
 }
 // 係数 src[0..l) から、長さ 2 l の変換の後ろ半分を作って dst[0..l) に置く。dst は src と同じでもよい。
 template <unsigned P> static void forward_upper(ZMod<P>* dst, const ZMod<P>* src, int l) {
  stage<false>(dst, src, l), Impl::template walk<false>(dst, l / 2, 0), Impl::template walk<false>(dst + l / 2, l / 2, 0);
 }
 // 長さ l の積の結果 c から、その多項式の長さ 2 l の変換を作って out[0..2l) に置く。多項式の x^l の係数は top (W 個。null なら 0) で、それより上は 0 であること。
 // c は l 次未満の係数になる。c は out + l でもよく、そのときは残らない。
 template <int W= 1, unsigned P> static void doubling(ZMod<P>* out, ZMod<P>* c, int l, const ZMod<P>* top= nullptr) {
  lift(out, c, l), Kern::inverse(c, l);
  for (int i= 0; top && i < W; ++i) c[i]-= top[i] + top[i];
  forward_upper(out + l, c, l);
  for (int i= 0; top && c != out + l && i < W; ++i) c[i]+= top[i];
 }
 // doubling の転置。長さ 2 l の積の結果 c の、l 次から 2 l - 1 次の係数を 0 次から詰めた多項式の、長さ l の変換を作って out[0..l) に置く。c は壊れる。out は c と同じでもよい。
 template <unsigned P> static void halving(ZMod<P>* out, ZMod<P>* c, int l) {
  ZMod<P>* d= c + l;
  Impl::template walk<true>(d, l / 2, 0), Impl::template walk<true>(d + l / 2, l / 2, 0), stage<true>(d, d, l);
  Kern::forward(d, l), lift(out, c, l, d);
 }
private:
 using u32= unsigned;
 template <bool inv, unsigned P> static void stage(ZMod<P>* dst, const ZMod<P>* src, int l) {
  assert(l >= 16 && (l & (l - 1)) == 0 && (P - 1) % unsigned(2 * l) == 0);
  if constexpr (LANES == 8) ntt_tree_internal::upper_stage<Impl, P, inv>(Impl::words(dst), Impl::words(src), l / 8);
  else {
   const int h= l / 2;
   const ZMod<P>* t= Impl::template twiddles<P>(h, inv);
   static const auto im= Impl::template unity_root<P>(4, inv).fixed();
   for (int j= 0; j < h; ++j) {
    if constexpr (inv) {
     const ZMod<P> u= src[j] * t[j], v= src[j + h] * t[2 * h + j];
     dst[j]= u + v, dst[j + h]= (u - v) * im;
    } else {
     const ZMod<P> u= src[j], v= src[j + h] * im;
     dst[j]= (u + v) * t[j], dst[j + h]= (u - v) * t[2 * h + j];
    }
   }
  }
 }
};

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
