#pragma once
// 合成の逆。f(0) = 0、f'(0) != 0 の f に対して、f(g) = g(f) = x (mod x^n) となる g の先頭 n 項を返す。
// f を f/f'(0) に正規化して f = x + ... とし、Lagrange 反転の鏡像の形
//   n [x^n] f(x)^i = [x^{n-i}] i (g(x)/x)^{-n}   (i = 1, ..., n)
// で (g/x)^{-n} を出してから、-1/n 乗 (fps::pow) で g/x に戻し、x を掛けて正規化を戻す。
// [x^n] f(x)^i を i = 1..n でまとめて求めるのが肝で、1/(1 - y f(x)) を x について
// Bostan–Mori (x -> x^2 の半分化) で k が 0 になるまで割る。y の次数が i を持つ。
// 手間は O(M(n) log n) (M は畳み込みの手間)。使うのは畳み込みと fps::inv / fps::pow だけ。
// 出典: noshi91「合成逆関数の O(N log^2 N)」https://noshi91.hatenablog.com/entry/2024/03/16/224034
// 核はテンプレート引数 Conv で受け、畳み込みの共通の口と fps に渡す。省くと既定の核になる。
// K は素数体の元で、-1/n 乗の指数に法を読むので mod() が要る (ZMod なら満たす)。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/fps.hpp"

namespace compose_inv_internal {
// A (hA 行 wA 列) と B (hB 行 wB 列) の積。行が x の次数、列が y の次数で、結果は hA+hB-1 行 wC = wA+wB-1 列。
// 行を stride = wC で並べて 1 本に潰すと、y の次数が stride を超えないので桁上がりしない。
template <class Conv, class K>
std::vector<K> bivariate_convolve(const std::vector<K>& a, int hA, int wA, const std::vector<K>& b, int hB, int wB, int wC) {
 std::vector<K> fa(std::size_t(hA) * wC, K()), fb(std::size_t(hB) * wC, K());
 for (int i= 0; i < hA; ++i) std::copy(a.begin() + std::size_t(i) * wA, a.begin() + std::size_t(i) * wA + wA, fa.begin() + std::size_t(i) * wC);
 for (int i= 0; i < hB; ++i) std::copy(b.begin() + std::size_t(i) * wB, b.begin() + std::size_t(i) * wB + wB, fb.begin() + std::size_t(i) * wC);
 std::vector<K> fc= convolve<Conv>(fa, fb);
 std::vector<K> c(std::size_t(hA + hB - 1) * wC, K());
 for (int i= 0; i < hA + hB - 1; ++i) std::copy(fc.begin() + std::size_t(i) * wC, fc.begin() + std::size_t(i) * wC + wC, c.begin() + std::size_t(i) * wC);
 return c;
}
// [x^k] f(x)^i を i = 0..n でまとめて返す (y の多項式として)。
// P = 1、Q = 1 - y f(x) から始めて、[x^k] P/Q を Bostan–Mori で k が 0 になるまで割る。
// 各段で P <- (P Q(-x,y)) の x の偶奇の半分、Q <- (Q Q(-x,y)) の偶数次の半分、k <- k/2。
// y の次数は段ごとに倍になるので、n + 1 で切る。
template <class Conv, class K>
std::vector<K> coef_of_fps_pows(const std::vector<K>& f, int k, int n) {
 assert(int(f.size()) == k + 1 && k >= 0 && n >= 0);
 int W= 2;  // y の幅 (次数 + 1)
 const int h0= k + 1;
 std::vector<K> P(std::size_t(h0) * W, K()), Q(std::size_t(h0) * W, K());
 P[0]= K(1), Q[0]= K(1);
 for (int i= 0; i <= k; ++i) Q[std::size_t(i) * W + 1]= -f[i];
 int kk= k;
 while (kk > 0) {
  std::vector<K> R(Q);  // Q(-x, y)
  for (int i= 1; i <= kk; i+= 2) {
   const std::size_t o= std::size_t(i) * W;
   for (int j= 0; j < W; ++j) R[o + j]= -R[o + j];
  }
  const int h= kk + 1, wC= 2 * W - 1;
  std::vector<K> F= compose_inv_internal::bivariate_convolve<Conv>(P, h, W, R, h, W, wC);
  std::vector<K> G= compose_inv_internal::bivariate_convolve<Conv>(Q, h, W, R, h, W, wC);
  const int k2= kk >> 1, W2= std::min(wC, n + 1);
  std::vector<K> P2(std::size_t(k2 + 1) * W2, K()), Q2(std::size_t(k2 + 1) * W2, K());
  for (int i= 0; i <= k2; ++i) {
   const int rp= 2 * i + (kk & 1);
   std::copy(F.begin() + std::size_t(rp) * wC, F.begin() + std::size_t(rp) * wC + W2, P2.begin() + std::size_t(i) * W2);
   std::copy(G.begin() + std::size_t(2 * i) * wC, G.begin() + std::size_t(2 * i) * wC + W2, Q2.begin() + std::size_t(i) * W2);
  }
  P= std::move(P2), Q= std::move(Q2), W= W2, kk= k2;
 }
 // 答えは y の多項式どうしの商 P(0, y) / Q(0, y) の先頭 n + 1 項。
 const std::vector<K> iv= fps::inv<Conv>(Q, n + 1);
 std::vector<K> res(n + 1);
 convolve_range<Conv>(P.data(), W, iv.data(), n + 1, 0, n + 1, res.data());
 return res;
}
}  // namespace compose_inv_internal

// f の合成の逆 g の先頭 n 項 (g[0] = 0)。f(0) = 0、f'(0) != 0。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> compose_inv(const std::vector<K>& f, int n) {
 assert(n >= 1 && !f.empty() && f[0] == K());
 std::vector<K> g(n, K());
 if (n == 1) return g;
 assert(int(f.size()) >= 2 && f[1] != K());
 const int m= n - 1;  // 求める最大次数
 const K c= f[1], ci= c.inv();
 std::vector<K> fn(n, K());  // f を f'(0) で割る。n 次以上は使わない
 for (int i= 1; i <= m && i < int(f.size()); ++i) fn[i]= f[i] * ci;
 const std::vector<K> A= compose_inv_internal::coef_of_fps_pows<Conv>(fn, m, m);
 // C(x) = Σ_{i=1..m} (m A_i / i) x^{m-i} = (g/x)^{-m} の先頭 m 項 (の逆順)。
 std::vector<K> C(m);
 for (int i= 1; i <= m; ++i) C[m - i]= K(m) * A[i] / K(i);
 // g/x = C^{-1/m}。
 const unsigned long long e= (unsigned long long)K::mod() - (unsigned long long)K(m).inv().val();
 const std::vector<K> D= fps::pow<Conv>(C, e, m);
 // g = x D。正規化を戻す (g_i *= c^{-i})。
 K pw= K(1);
 for (int i= 1; i < n; ++i) pw*= ci, g[i]= D[i - 1] * pw;
 return g;
}
