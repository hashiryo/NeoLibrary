#pragma once
// 合成 (compose.hpp) の段の計算。入力の変換、a(x) b(-x) の形の積 (ntt_graeffe.hpp)、逆変換を、区画ごとに続けて済ませる。別々に呼ぶと、キャッシュに載らない長さでは、同じ配列をメモリから何度も読み直すことになる。
// 2 変数の多項式を 1 本に並べた形 (幅 h の行を 2 h ごとに置く) に合わせてあり、行と行の間の、使わない所を読み書きしない。
#include <algorithm>
#include "neo/base/core/convolve/ntt_graeffe.hpp"

// AVX2 の実装は別のファイルに置き、スカラーの核を先に選んだときは読まない (提出用の展開で、使わない分を外せるように)。
template <class Impl> struct NttComposeAvx2;
#if NEO_NTT_KERNEL != NEO_NTT_KERNEL_SCALAR
#include "neo/base/core/convolve/ntt_avx2_compose.hpp"
#endif

template <class Kern> struct NttCompose {
 using Impl= typename Kern::impl;
 using Pair= NttGraeffe<Kern>;
 static constexpr bool SIMD= Kern::LANES == 8;
 // l は 128 以上の 2 の冪で、P - 1 を割る。zero と drop は 2 の冪で、l / 4 以下。
 // 入力の、添字の bit zero が立つ所は 0 とみなす (中身は何でもよい)。出力の、添字の bit drop が立つ所は要らないとみなす (中身は不定になる)。
 // q (長さ l の係数) を変換に替え、dst を graeffe<0>(q, q) の係数にする。dst は q と同じでもよい (q の変換は残らない)。
 // p を渡すと、p も変換に替えてから、p を graeffe<1>(p, q) の係数にする。どちらの入力も、後ろ半分は、先頭の zero 個のほかを 0 とみなす。
 template <unsigned P> static void halve(ZMod<P>* dst, ZMod<P>* q, int l, int zero, int drop, ZMod<P>* p= nullptr) {
  if constexpr (SIMD)
   if (zero >= 8) {
    unsigned* const w= p ? Impl::words(p) : nullptr;
    return NttComposeAvx2<Impl>::template halve<P>(w, Impl::words(q), w, Impl::words(dst), l / 8, zero / 8, drop / 8, l / 8);
   }
  for (ZMod<P>* a : {p, q})
   if (a) clear(a, l / 2, zero), std::fill(a + l / 2 + zero, a + l, ZMod<P>()), Kern::forward(a, l, zero);
  if (p) Pair::template graeffe<1>(p, p, q, l), Kern::inverse(p, l / 2, drop);
  Pair::template graeffe<0>(dst, q, q, l), Kern::inverse(dst, l / 2, drop);
 }
 // p (長さ l / 2 の係数) を変換に替え、dst を graeffe_up(p, q) の係数にする。q は長さ l の変換。正しいのは dst の後ろ半分だけ。
 template <unsigned P> static void raise(ZMod<P>* dst, ZMod<P>* p, const ZMod<P>* q, int l, int zero, int drop) {
  if constexpr (SIMD)
   if (zero >= 8) return NttComposeAvx2<Impl>::template raise<P>(Impl::words(dst), Impl::words(p), Impl::words(q), l / 8, zero / 8, drop / 8, l / 8);
  clear(p, l / 2, zero), Kern::forward(p, l / 2, zero), Pair::graeffe_up(dst, p, q, l), Kern::inverse(dst, l, drop);
 }
private:
 template <class K> static void clear(K* a, int n, int pad) {
  for (int i= pad; i < n; i+= 2 * pad) std::fill(a + i, a + i + pad, K());
 }
};
