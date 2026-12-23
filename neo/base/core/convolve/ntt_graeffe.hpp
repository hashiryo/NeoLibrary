#pragma once
// a(x) b(-x) の形の積を、変換のまま取る関数。単独の NTT の核 (ntt_common.hpp の Kernel) に足すもので、核の変換を外から使うので、どちらの核でも同じ口になる。
// 線形漸化式の第 k 項 (linear_recurrence.hpp)、多項式の根 (poly_roots.hpp)、合成 (compose.hpp) が使う。核に入れないのは、使わない道具の、1 ファイルに展開した大きさを増やさないため。
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/ntt_common.hpp"

// AVX2 の実装は別のファイルに置き、スカラーの核を先に選んだときは読まない (提出用の展開で、使わない分を外せるように)。
template <class Impl> struct NttGraeffeAvx2;
#if NEO_NTT_KERNEL != NEO_NTT_KERNEL_SCALAR
#include "neo/base/core/convolve/ntt_avx2_graeffe.hpp"
#endif

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3,unroll-loops")
#endif

template <class Kern> struct NttGraeffe {
 using Impl= typename Kern::impl;
 static constexpr int LANES= Kern::LANES;
 // a(x) b(-x) から次数の偶奇が par の項だけを取り、x^par で割って x^2 を x に替えたもの。a と b は長さ l、dst は長さ l / 2 の変換で、dst は a や b と同じでもよい。
 template <int par, unsigned P> static void graeffe(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l) {
  check<P>(l);
  if constexpr (LANES == 8) {
   if (par == 0 && a == b) NttGraeffeAvx2<Impl>::template graeffe<P, 0, true>(Impl::words(dst), Impl::words(a), Impl::words(a), l / 8, 0, l / 16);
   else NttGraeffeAvx2<Impl>::template graeffe<P, par, false>(Impl::words(dst), Impl::words(a), Impl::words(b), l / 8, 0, l / 16);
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
  if constexpr (LANES == 8) NttGraeffeAvx2<Impl>::template graeffe_up<P>(Impl::words(dst), Impl::words(p), Impl::words(q), l / 8, 0, l / 16);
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
