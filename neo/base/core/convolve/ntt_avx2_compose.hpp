#pragma once
// 合成の段の計算 (ntt_compose.hpp) の AVX2 の実装。Impl は核の中身で、長さは葉 (8 語のベクトル) の数で受ける。
#include <algorithm>
#include "neo/base/core/convolve/ntt_avx2_graeffe.hpp"

template <class Impl> struct NttComposeAvx2 {
 using u32= unsigned;
 using Pair= NttGraeffeAvx2<Impl>;
 using Stages= typename Impl::Stages;
 // q (葉 m 個分の係数) を変換に替え、dq を q(x) q(-x) の偶数次の係数にする。p が null でなければ、p も変換に替え、dp を p(x) q(-x) の奇数次の係数にする。節 (先頭が first で、葉が nv 個) ごとに、変換と積と逆変換を済ませる。
 template <unsigned P, bool lazy= false> static void halve(u32* p, u32* q, u32* dp, u32* dq, int m, int zero, int drop, int nv, int first= 0) {
  const bool last= Stages::fits(nv, zero) && Stages::fits(nv / 2, drop);
  for (u32* d : {p, q})
   if (d && nv == m && !last && 8 * zero <= nv) {
    // いちばん上の段。後ろ半分は、先頭の zero ベクトルのほかを 0 とみなす。
    std::fill_n(d + 6 * nv, 8 * zero, 0);
    Stages::template stage4<P, false>(d, nv, nv, zero, 0, 2 * zero), Stages::template stage4<P, false, 0, 1>(d, nv, nv, zero, 2 * zero);
   } else if (d) {
    if (nv == m) std::fill(d + 4 * nv + 8 * zero, d + 8 * nv, 0);
    Stages::template down<P>(d + 8 * first, nv, zero, last);
   }
  if (last) {
   if (p) Pair::template graeffe<P, 1, false>(dp, p, q, m, first / 2, nv / 2);
   Pair::template graeffe<P, 0, true>(dq, q, q, m, first / 2, nv / 2);
  } else
   for (int t= 0; t < 4; ++t) halve<P, true>(p, q, dp, dq, m, zero, drop, nv / 4, first + t * nv / 4);
  for (u32* d : {p ? dp : nullptr, dq})
   if (d) Stages::template up<P, lazy>(d + 4 * first, nv / 2, drop, last);
 }
 // p (葉 m / 2 個分の係数) を変換に替えながら、dst を p(x^2) q(-x) の係数の後ろ半分にする。q は変換。
 template <unsigned P, bool lazy= false> static void raise(u32* dst, u32* p, const u32* q, int m, int zero, int drop, int nv, int first= 0) {
  const bool last= Stages::fits(nv / 2, zero) && Stages::fits(nv, drop);
  Stages::template down<P>(p + 4 * first, nv / 2, zero, last);
  if (last) Pair::template graeffe_up<P>(dst, p, q, m, first / 2, nv / 2);
  else
   for (int t= 0; t < 4; ++t) raise<P, true>(dst, p, q, m, zero, drop, nv / 4, first + t * nv / 4);
  if (nv == m && !last && 4 * drop < nv) Stages::template stage4<P, true, 0, 2>(dst, nv, nv, drop);  // 前半は要らない
  else Stages::template up<P, lazy>(dst + 8 * first, nv, drop, last);
 }
};
