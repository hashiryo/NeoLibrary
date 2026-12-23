#pragma once
// 合成 (compose.hpp) の段の計算。分母と分子の x の幅を半分にしていく descend と、その転置の ascend がある。
// 1 段は、変換、a(x) b(-x) の形の積 (ntt_graeffe.hpp)、逆変換と、x の幅の切り詰めからなる。AVX2 の核では、積の変換から次の段の変換を直に作り、段の間で係数に戻さない (ntt_avx2_compose.hpp)。
// 2 変数の多項式は、幅 h の行を 2 h ごとに置いて 1 本に並べる。行と行の間の使わない所は、中身が何でもよい。
#include <algorithm>
#include "neo/base/core/convolve/ntt_graeffe.hpp"

// AVX2 の実装は別のファイルに置き、スカラーの核を先に選んだときは読まない (提出用の展開で、使わない分を外せるように)。
template <class Impl, unsigned P> struct NttLevels;
#if NEO_NTT_KERNEL != NEO_NTT_KERNEL_SCALAR
#include "neo/base/core/convolve/ntt_avx2_compose.hpp"
#endif

template <class Kern> struct NttCompose {
 using Impl= typename Kern::impl;
 using Pair= NttGraeffe<Kern>;
 // l は 128 以上の 2 の冪で、P - 1 を割る。h と bottom は 2 の冪で、bottom < h <= l / 4。
 // 幅 h の分母 q と分子 p (長さ l の係数。p は null でもよい) から、幅 bottom の分母と分子 (長さ l / 2) を作る。1 段ごとに、分母は q(x) q(-x) の偶数次、分子は p(x) q(-x) の奇数次の項になり、x の幅は半分、y の次数は倍になる。
 // 分母の行 0 (y^0 の係数) は 1 であること。y の最高次の行は、巻き付いて行 0 に重なるので、そこから分ける。
 // out を渡すと、分母の変換を段ごとに q, q + l, q + 2 l, ... に残し、最後の分母は out に置く。渡さなければ q に置き、変換は残らない。work は l 個の作業場。
 template <unsigned P> static void descend(ZMod<P>* q, ZMod<P>* p, int l, int h, int bottom, ZMod<P>* work, ZMod<P>* out= nullptr) {
  const auto finish= [&](ZMod<P>* v, int w) {
   for (ZMod<P>* a : {p, v})
    if (a) Kern::inverse(a, l / 2, w);
   if (p) std::fill(p + l / 2, p + l / 2 + w, ZMod<P>());
   std::copy(v, v + w, v + l / 2), v[l / 2]-= ZMod<P>(1), std::fill(v, v + w, ZMod<P>()), v[0]= ZMod<P>(1);
  };
  if constexpr (Kern::LANES == 8)
   if (chained(l, h, bottom)) {
    const int N= l / 8;
    ZMod<P>* const v= out ? out : q;
    unsigned* const w= Impl::words(work);
    multiply(v, q, l, h, p);
    for (int B= h / 8; 4 * B > bottom; B/= 2) NttLevels<Impl, P>{{Impl::words(v), p ? Impl::words(p) : nullptr}, {w, w + 2 * N}, {w + 4 * N, w + 6 * N}, out ? Impl::words(q+= l) : nullptr, N, B, N / (2 * B)}.down();
    return finish(v, bottom);
   }
  for (; h > bottom; h/= 2) {
   ZMod<P>* const v= !out ? q : h / 2 > bottom ? q + l : out;
   multiply(v, q, l, h, p), finish(v, h / 2);
   if (out) q+= l;
  }
 }
 // descend の転置。幅 bottom の P (長さ l / 2 の係数) から、1 段ごとに P(x^2, y) q(-x, y) の y の上半分を取り、幅 h の P を作って、その場所を返す。
 // q は、descend が残した分母の変換の、幅 h の段のもの。a と work は l 個ずつの領域で、P は a の先頭に置いて渡す。戻るとき、work は空いている方の領域の先頭になる。
 template <unsigned P> static ZMod<P>* ascend(ZMod<P>* a, ZMod<P>*& work, const ZMod<P>* q, int l, int h, int bottom) {
  const auto level= [&](int w) { return q + std::size_t(l) * __builtin_ctz(unsigned(h / w)); };
  const auto multiply_up= [&](ZMod<P>* dst, ZMod<P>* p, int w) { clear(p, l / 2, w / 2), Kern::forward(p, l / 2, w / 2), Pair::graeffe_up(dst, p, level(w), l); };
  ZMod<P>* p= a;
  int w= 2 * bottom;
  if constexpr (Kern::LANES == 8)
   if (chained(l, h, bottom)) {
    const int N= l / 8;
    multiply_up(work, a, w);
    for (int B= w / 4; w < h; B*= 2) w*= 2, NttLevels<Impl, P>{{Impl::words(work), nullptr}, {Impl::words(a), nullptr}, {Impl::words(a) + 2 * N, nullptr}, const_cast<unsigned*>(Impl::words(level(w))), N, B, N / (2 * B)}.up();
    Kern::inverse(work, l, h), p= work + l / 2, std::swap(a, work);
    return p;
   }
  for (; w <= h; w*= 2) multiply_up(work, p, w), Kern::inverse(work, l, w), p= work + l / 2, std::swap(a, work);
  return p;
 }
private:
 // 段をつなげて回せる長さか。
 static bool chained(int l, int h, int bottom) { return l >= 4096 && 16 * h <= l && bottom >= 8; }
 // 添字の bit pad が立つ所を 0 にする。
 template <class K> static void clear(K* a, int n, int pad) {
  for (int i= pad; i < n; i+= 2 * pad) std::fill(a + i, a + i + pad, K());
 }
 // 幅 h の q と p を変換に替え、dst を分母の、p を分子の、積の変換にする。後ろ半分は、先頭の h 個のほかを 0 とみなす。
 template <unsigned P> static void multiply(ZMod<P>* dst, ZMod<P>* q, int l, int h, ZMod<P>* p) {
  for (ZMod<P>* a : {p, q})
   if (a) clear(a, l / 2, h), std::fill(a + l / 2 + h, a + l, ZMod<P>()), Kern::forward(a, l, h);
  if (p) Pair::template graeffe<1>(p, p, q, l);
  Pair::template graeffe<0>(dst, q, q, l);
 }
};
