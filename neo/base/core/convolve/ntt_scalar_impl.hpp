#pragma once
// スカラーの実装 (基数 4)。核のヘッダ (ntt_scalar.hpp) が読む。
// 変換はいつも 1 点ごとの値まで下ろすので、forward と dft は同じものになる。1 / l は積の結果に掛けておき、inverse では掛けない。
#include <algorithm>
#include <utility>
#include <vector>
#include "neo/base/core/convolve/ntt_common.hpp"

namespace ntt_internal {
struct Scalar {
 static constexpr int LANES= 1;
 // 1 の原始 n 乗根 (inv ならその逆)。
 template <unsigned P> static ZMod<P> unity_root(int n, bool inv) {
  const u64 e= u64(P - 1) / unsigned(n);
  return pow_mod(primitive_root<P>(), inv ? P - 1 - e : e);
 }
 // 長さ 4 h の段のひねり [w^j | w^{2j} | w^{3j}] (0 <= j < h)。w は 1 の原始 4 h 乗根 (inv ならその逆)。長さごとに 1 回だけ作る。
 template <unsigned P> static const ZMod<P>* twiddles(int h, bool inv) {
  static thread_local std::vector<ZMod<P>> table[2][30];
  auto& t= table[inv][__builtin_ctz(unsigned(h))];
  if (t.empty()) {
   t.resize(3 * h);
   ZMod<P> r= 1;
   for (int k= 0; k < 3; ++k) {
    r*= unity_root<P>(4 * h, inv), t[k * h]= 1;
    for (int j= 1; j < h; ++j) t[k * h + j]= t[k * h + j - 1] * r;
   }
  }
  return t.data();
 }
 // 順変換は DIF で上の段から、逆変換は DIT で下の段から回す。l の指数が奇数なら、いちばん下に基数 2 の段 (ひねりは 1) を置く。
 template <bool inv, unsigned P> static void walk(ZMod<P>* a, int l, int pad) {
  const auto stage2= [&] {
   for (int i= 0; i < l; i+= 2) {
    const ZMod<P> u= a[i], v= a[i + 1];
    a[i]= u + v, a[i + 1]= u - v;
   }
  };
  static const auto im= unity_root<P>(4, inv).fixed();
  const auto stage4= [&](int len) {
   const int h= len >> 2, run= pad && pad < h ? pad : h;
   const ZMod<P>* t= twiddles<P>(h, inv);
   for (int i= 0; i < l; i+= len)
    for (int s= 0; s < h; s+= 2 * run)
     for (int j= s; j < s + run; ++j) {
      ZMod<P> *p= a + i + j, u0= p[0], u1= p[h], u2= p[2 * h], u3= p[3 * h];
      if constexpr (inv) std::swap(u1, u2), u1*= t[j], u2*= t[h + j], u3*= t[2 * h + j];
      const ZMod<P> t0= u0 + u2, t1= u0 - u2, t2= u1 + u3, t3= (u1 - u3) * im;
      p[0]= t0 + t2;
      if constexpr (inv) p[h]= t1 + t3, p[2 * h]= t0 - t2, p[3 * h]= t1 - t3;
      else p[h]= (t0 - t2) * t[h + j], p[2 * h]= (t1 + t3) * t[j], p[3 * h]= (t1 - t3) * t[2 * h + j];
     }
  };
  const bool odd= __builtin_ctz(unsigned(l)) & 1;
  if (!inv && pad && pad == l / 2) std::fill(a + pad, a + l, ZMod<P>());
  if constexpr (inv) {
   if (odd) stage2();
   for (int len= odd ? 8 : 4; len <= l; len<<= 2) stage4(len);
  } else {
   for (int len= l; len >= 4; len>>= 2) stage4(len);
   if (odd) stage2();
  }
 }
 template <bool inv, unsigned P> static void dft(ZMod<P>* a, int n) {
  walk<inv>(a, n, 0);
  if constexpr (inv) {
   const auto c= ZMod<P>(n).inv().fixed();
   for (int i= 0; i < n; ++i) a[i]*= c;
  }
 }
 template <bool add, unsigned P> static void mul(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l) {
  const auto c= ZMod<P>(l).inv().fixed();
  for (int i= 0; i < l; ++i) {
   const ZMod<P> r= a[i] * b[i] * c;
   dst[i]= add ? dst[i] + r : r;
  }
 }
 template <bool fwd, unsigned P> static void product(ZMod<P>* dst, const ZMod<P>* const* a, const ZMod<P>* const* b, int terms, int l, int zero, int drop) {
  if constexpr (fwd) walk<false>(dst, l, zero);
  mul<false>(dst, a[0], b[0], l);
  for (int t= 1; t < terms; ++t) mul<true>(dst, a[t], b[t], l);
  walk<true>(dst, l, drop);
 }
 template <int par, unsigned P> static void graeffe(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l) {
  // 1 / (2 z)。z は対の評価点で、偶数次だけのときは 1 / 2。どちらも、積の結果に掛ける 1 / (l / 2) を込めておく。
  static thread_local std::vector<ZMod<P>> table[30];
  auto& t= table[__builtin_ctz(unsigned(l))];
  const ZMod<P> half= ZMod<P>(l).inv();
  if (par && t.empty()) {
   t.assign(l / 2, half);
   for (int n= 1; n < l / 2; n*= 2) {
    const auto w= pow_mod(unity_root<P>(l, true), l / (4 * n)).fixed();
    for (int i= n; i < 2 * n; ++i) t[i]= t[i - n] * w;
   }
  }
  for (int k= 0; k < l / 2; ++k) {
   const ZMod<P> x= a[2 * k] * b[2 * k + 1], y= a[2 * k + 1] * b[2 * k];
   dst[k]= par ? (x - y) * t[k] : (x + y) * half;
  }
 }
 template <unsigned P> static void graeffe_up(ZMod<P>* dst, const ZMod<P>* p, const ZMod<P>* q, int l) {
  const auto c= ZMod<P>(l).inv().fixed();
  for (int k= 0; k < l / 2; ++k) {
   const ZMod<P> x= q[2 * k], y= q[2 * k + 1], r= p[k] * c;
   dst[2 * k]= r * y, dst[2 * k + 1]= r * x;
  }
 }
 // 作業の配列は使い回す (relaxed のように、小さい畳み込みを何度も呼ぶ道具のため)。
 template <unsigned P> static void convolve(const ZMod<P>* a, int n, const ZMod<P>* b, int m, int lo, int hi, int l, ZMod<P>* out) {
  static thread_local std::vector<ZMod<P>> fa, fb;
  const bool square= a == b && n == m;
  fa.assign(a, a + n), fa.resize(l), walk<false>(fa.data(), l, 0);
  if (!square) fb.assign(b, b + m), fb.resize(l), walk<false>(fb.data(), l, 0);
  mul<false>(fa.data(), fa.data(), square ? fa.data() : fb.data(), l), walk<true>(fa.data(), l, 0);
  std::copy(fa.begin() + lo, fa.begin() + hi, out);
 }
};
}  // namespace ntt_internal
