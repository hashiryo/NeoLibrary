#pragma once
// 2 変数の形式的冪級数の逆元。f(x, y) の 1/f を mod (x^n, y^m) で求める (f[0] != 0)。
// f と答えは行優先 (i * m + j が x^i y^j の係数) の n * m 個。
// 行優先の平らな添字 i = j + i * m (y が速い) は積で足し算になるので、1 変数の fps::inv と同じ Newton
// (len を倍にして g <- g - g (f g - 1) の高い側を足す) がそのまま回る。
// 積は巡回畳み込みで、クラス chi[i] = (i / m) mod 2 の 2 本に分けて取る (多変数の畳み込みのランクの変数の 2 次元版)。
// 変換の長さは pow2(nlen) でよい: 折り返した項は平らな添字 len 未満にしか来ないので、
// 2 回目の積の前に [0, len) を 0 に戻せば、読む [len, nlen) は汚れない。
// 2 回目の積の前には、真の係数 (クラス chi[i]) だけを残してほかのクラス (y の次数が m を超えた項) を捨てる。
// 手間は O(M(nm) log(nm))。核は dft / idft を持つ単独の NTT (ntt.hpp の Ntt など) をテンプレート引数で受ける。
// このヘッダは核を読まず、核は使う側が include する。
// K は法がコンパイル時に決まった ZMod。n = 1 と m = 1 は 1 変数の fps::inv に落とす。
// 出典: Library Checker の inv_of_formal_power_series_2d の sansen の提出 (349087) の形 (2026-11-29 に参照)。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"
#include "neo/base/core/poly/fps.hpp"

// f は行優先で n * m 個。1/f を行優先で n * m 個返す。
template <class Ntt, class K>
std::vector<K> inv_2d(const std::vector<K>& f, int n, int m) {
 assert(n >= 1 && m >= 1 && int(f.size()) == std::size_t(n) * m && f[0] != K());
 if (n == 1) return fps::inv<Ntt>(f, m);
 if (m == 1) {
  std::vector<K> f1(n);
  for (int i= 0; i < n; ++i) f1[i]= f[std::size_t(i) * m];
  return fps::inv<Ntt>(f1, n);
 }
 constexpr unsigned P= ntt_internal::static_ntt_mod<K>::mod;
 const int N= n * m;
 std::vector<K> g(1, f[0].inv());
 while (int(g.size()) < N) {
  const int len= int(g.size()), nlen= std::min(N, 2 * len);
  int sz= 1;
  while (sz < nlen) sz<<= 1;
  std::vector<K> p(std::size_t(2) * sz, K()), q(std::size_t(2) * sz, K());
  for (int i= 0; i < nlen; ++i) p[std::size_t((i / m) & 1) * sz + i]= f[i];
  for (int i= 0; i < len; ++i) q[std::size_t((i / m) & 1) * sz + i]= g[i];
  for (int t= 0; t < 2; ++t) Ntt::template dft<P>(p.data() + std::size_t(t) * sz, sz);
  for (int t= 0; t < 2; ++t) Ntt::template dft<P>(q.data() + std::size_t(t) * sz, sz);
  for (int k= 0; k < sz; ++k) {
   const K a0= p[k], a1= p[std::size_t(sz) + k], b0= q[k], b1= q[std::size_t(sz) + k];
   p[k]= a0 * b0 + a1 * b1;
   p[std::size_t(sz) + k]= a0 * b1 + a1 * b0;
  }
  for (int t= 0; t < 2; ++t) Ntt::template idft<P>(p.data() + std::size_t(t) * sz, sz);
  // 真の係数 (クラス chi[i]) だけを残し、y の次数が m を超えた項 (ほかのクラス) を捨てる。
  // あわせて f g - 1 の [0, len) を 0 に戻す (折り返しもここにしか来ない)。
  {
   std::vector<K> h(std::size_t(2) * sz, K());
   for (int i= len; i < nlen; ++i) {
    const std::size_t c= std::size_t((i / m) & 1) * sz;
    h[c + i]= p[c + i];
   }
   p= std::move(h);
  }
  for (int t= 0; t < 2; ++t) Ntt::template dft<P>(p.data() + std::size_t(t) * sz, sz);
  for (int k= 0; k < sz; ++k) {
   const K a0= p[k], a1= p[std::size_t(sz) + k], b0= q[k], b1= q[std::size_t(sz) + k];
   p[k]= a0 * b0 + a1 * b1;
   p[std::size_t(sz) + k]= a0 * b1 + a1 * b0;
  }
  for (int t= 0; t < 2; ++t) Ntt::template idft<P>(p.data() + std::size_t(t) * sz, sz);
  for (int i= len; i < nlen; ++i) g.push_back(-p[std::size_t((i / m) & 1) * sz + i]);
 }
 return g;
}
