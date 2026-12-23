#pragma once
// 2 変数の形式的冪級数の逆元。f(x, y) の 1/f を mod (x^n, y^m) で求める (f[0] != 0)。
// f と答えは行優先 (i * m + j が x^i y^j の係数) の n * m 個。
// 行優先の平らな添字 i = j + i * m (y が速い) は積で足し算になるので、1 変数の fps::inv と同じ Newton
// (len を倍にして g <- g - g (f g - 1) の高い側を足す) がそのまま回る。
// 積は巡回畳み込みで、クラス chi[i] = (i / m) mod 2 の 2 本に分けて取る (多変数の畳み込みのランクの変数の 2 次元版)。
// 変換の長さは pow2(nlen) でよい (16 未満は 16): 折り返した項は平らな添字 len 未満にしか来ないので、
// 2 回目の積の前に [0, len) を 0 に戻せば、読む [len, nlen) は汚れない。
// 2 回目の積の前には、真の係数 (クラス chi[i]) だけを残してほかのクラス (y の次数が m を超えた項) を捨てる。
// 変換は核の forward (葉を長さ 8 の区画に残す) で取り、クラスの組の積は product_sum でまとめて逆変換する。
// 作業の配列は最初に 1 度だけ取って、全部の段で使い回す。
// 手間は O(M(nm) log(nm))。核は forward / product_sum を持つ NTT (ntt.hpp の Ntt、ntt_scalar.hpp の NttScalar) を
// テンプレート引数で受ける。このヘッダは核を読まず、核は使う側が include する。
// K は法がコンパイル時に決まった ZMod。n = 1 と m = 1 は 1 変数の fps::inv に落とす。
// 出典: Library Checker の inv_of_formal_power_series_2d の sansen の提出 (349087) の形 (2026-11-29 に参照)。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"
#include "neo/base/core/poly/fps.hpp"

namespace inv2d_internal {
// 平らな添字の [0, count) を、行の番号の偶奇で x0 と x1 に分ける (ほかは 0)。長さ sz。
template <class K> void split(const K* f, int count, int m, K* x0, K* x1, int sz) {
 for (int r= 0, i= 0; i < count; ++r, i+= m) {
  const int e= std::min(count, i + m);
  K* x= r & 1 ? x1 : x0;
  K* y= r & 1 ? x0 : x1;
  std::copy(f + i, f + e, x + i), std::fill(y + i, y + e, K());
 }
 std::fill(x0 + count, x0 + sz, K()), std::fill(x1 + count, x1 + sz, K());
}
}  // namespace inv2d_internal
// f は行優先で n * m 個。1/f を行優先で n * m 個返す。
template <class Ntt, class K>
std::vector<K> inv_2d(const std::vector<K>& f, int n, int m) {
 assert(n >= 1 && m >= 1 && f.size() == std::size_t(n) * m && f[0] != K());
 if (n == 1) return fps::inv<Ntt>(f, m);
 if (m == 1) {
  std::vector<K> f1(n);
  for (int i= 0; i < n; ++i) f1[i]= f[std::size_t(i) * m];
  return fps::inv<Ntt>(f1, n);
 }
 constexpr unsigned P= ntt_internal::static_ntt_mod<K>::mod;
 const int N= n * m;
 std::vector<K> g(N);
 g[0]= f[0].inv();
 int cap= 16;
 while (cap < N) cap<<= 1;
 fps::fps_internal::Buf<K> buf(std::size_t(5) * cap);
 for (int len= 1; len < N; len*= 2) {
  const int nlen= std::min(N, 2 * len);
  int sz= 16;
  while (sz < nlen) sz<<= 1;
  K* a0= buf.data();
  K* a1= a0 + sz;
  K* b0= a1 + sz;
  K* b1= b0 + sz;
  K* d= b1 + sz;
  inv2d_internal::split(f.data(), nlen, m, a0, a1, sz), inv2d_internal::split(g.data(), len, m, b0, b1, sz);
  Ntt::template forward<P>(a0, sz), Ntt::template forward<P>(a1, sz);
  Ntt::template forward<P>(b0, sz, sz / 2), Ntt::template forward<P>(b1, sz, sz / 2);
  // e = f g: クラス 0 は a0 b0 + a1 b1、クラス 1 は a0 b1 + a1 b0
  {
   const K* x[2]= {a0, a1};
   const K* y0[2]= {b0, b1};
   const K* y1[2]= {b1, b0};
   Ntt::template product_sum<P>(d, x, y0, 2, sz);
   Ntt::template product_sum<P>(a0, x, y1, 2, sz);
  }
  K* e0= d;
  K* e1= a0;
  // 真の係数 (クラス (i / m) & 1) だけを残して、[0, len) (f g - 1 の 0 と折り返し) と [nlen, sz) を 0 にする
  std::fill(e0, e0 + len, K()), std::fill(e1, e1 + len, K());
  std::fill(e0 + nlen, e0 + sz, K()), std::fill(e1 + nlen, e1 + sz, K());
  for (int r= len / m, i= r * m; i < nlen; ++r, i+= m) {
   const int lo= std::max(i, len), hi= std::min(nlen, i + m);
   K* off= r & 1 ? e0 : e1;
   std::fill(off + lo, off + hi, K());
  }
  Ntt::template forward<P>(e0, sz), Ntt::template forward<P>(e1, sz);
  {
   const K* x[2]= {e0, e1};
   const K* y0[2]= {b0, b1};
   const K* y1[2]= {b1, b0};
   Ntt::template product_sum<P>(a1, x, y0, 2, sz);
   Ntt::template product_sum<P>(e0, x, y1, 2, sz);
  }
  for (int r= len / m, i= r * m; i < nlen; ++r, i+= m) {
   const int lo= std::max(i, len), hi= std::min(nlen, i + m);
   const K* h= r & 1 ? e0 : a1;
   for (int j= lo; j < hi; ++j) g[j]= -h[j];
  }
 }
 return g;
}
