#pragma once
// 合成の逆。f(0) = 0、f'(0) != 0 の f に対して、f(g) = g(f) = x (mod x^n) となる g の先頭 n 項を返す。
// f を f/f'(0) に正規化して f = x + ... とし、Lagrange 反転の鏡像の形
//   n [x^n] f(x)^i = [x^{n-i}] i (g(x)/x)^{-n}   (i = 1, ..., n)
// で (g/x)^{-n} を出してから、-1/n 乗 (fps::pow) で g/x に戻し、x を掛けて正規化を戻す。
// [x^n] f(x)^i を i = 1..n でまとめて求めるのが肝で、1/(1 - y f(x)) を x について Bostan–Mori (x -> x^2 の半分化) で k が 0 になるまで割る。y の次数が i を持つ。
// 手間は O(M(n) log n) (M は畳み込みの手間)。
// 肝の段は 2 本の道を持つ。核が変換の口 (dft、idft、even_dft) を持ち、m >= 32 で 4M <= 2^20 のとき (m = n - 1、M は m 以上の最小の 2 の冪) は、変換の値を段から段へ持ち越す倍々の道を通る。
// 核に変換の口が無いとき (Naive に回る法、ntt_friendly でない素数、実行時の法など) と、その外の大きさでは、段ごとに 2 本の畳み込みを組み直す道に回す。
// どちらの道も fps::inv と fps::pow を Conv で回す。
// 倍々の道の並び: x を下位に置き、index = y * S + x とする。段 t の P と Q は長さ Lc = 4m で、歩幅は S = 2^{T-t+1}。
// Q は円環で上端の行 (y = 2^t) が行 0 (値 1) に巻き付いた形で、P の行 0 は既知の多項式。
// 1 段は dft(Lc) を P と Q の 2 本、点ごとの積 (どちらも Q(-x) を掛ける)、even_dft と idft(2m) を 2 本ずつで、次の段の順変換は要らない。
// x の偶奇の選択が奇数の段は、巡回の x^{-1} 倍 (評価点の値で割る) を挟んで even_dft で取る (x^{-1} 倍は偶数位置を 1 つずらす)。
// 上端の行は積の円環で行 0 に巻き付くので、既知の行 0 を引いて index 2m に移し、行 0 を既知の値に戻す。
// 出典: noshi91「合成逆関数の O(N log^2 N)」https://noshi91.hatenablog.com/entry/2024/03/16/224034
// 核はテンプレート引数 Conv で受け、畳み込みの共通の口と fps、核が持つ変換の口に渡す。省くと既定の核になる。
// K は素数体の元で、-1/n 乗の指数に法を読むので mod() が要る (ZMod なら満たす)。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/fps.hpp"

namespace compose_inv_internal {
// 核 Conv が K の変換の口 (dft、idft、even_dft) を持つか。持たなければ範囲の積の道に回る。
template <class Conv, class K> constexpr bool has_transforms= requires(K* p) {
 Conv::dft(p, 2), Conv::idft(p, 2), Conv::even_dft(p, 2);
};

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

// 範囲の積の道: [x^k] f(x)^i を i = 0..n でまとめて返す (y の多項式として)。
// P = 1、Q = 1 - y f(x) から始めて、[x^k] P/Q を Bostan–Mori で k が 0 になるまで割る。
// 各段で P <- (P Q(-x,y)) の x の偶奇の半分、Q <- (Q Q(-x,y)) の偶数次の半分、k <- k/2。
// y の次数は段ごとに倍になるので、n + 1 で切る。
template <class Conv, class K>
std::vector<K> coef_of_fps_pows_range(const std::vector<K>& f, int k, int n) {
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

// 倍々の道: 変換の値を段から段へ持ち越す。
template <class Conv, class K> std::vector<K> coef_of_fps_pows_doubling(const std::vector<K>& f, int k, int n) {
 assert(int(f.size()) == k + 1 && k >= 0 && n >= 0);
 std::vector<K> res(n + 1, K());
 if (k == 0) {  // Q = 1 - y f[0]、P = 1: 商は 1/(1 - f[0] y)
  res[0]= K(1);
  for (int i= 1; i <= n; ++i) res[i]= res[i - 1] * f[0];
  return res;
 }
 int levels= 0;
 for (int t= k; t; t>>= 1) ++levels;
 const int m= 1 << levels, Lc= 4 * m, half= 2 * m;
 std::vector<K> P(Lc, K()), Q(Lc, K()), TP(Lc, K()), TQ(Lc, K());
 std::vector<K> prow(std::size_t(k) + 1), prow2(std::size_t(k) + 2), ptop(std::size_t(k) + 2), qtop(std::size_t(k) + 2);
 // 段 0: P = 1、Q = 1 - y f(x)。行 y=1 は index S_0 = 2m。
 {
  const std::size_t S0= std::size_t(2) * m;
  P[0]= K(1), Q[0]= K(1);
  for (int i= 0; i <= k; ++i) Q[S0 + i]= -f[i];
 }
 // 奇数次の選択を使う段があるか (あれば x^{-1} の変換を 1 回作る)
 bool need_odd= false;
 for (int t= k; t > 0; t>>= 1)
  if (t & 1) need_odd= true;
 std::vector<K> inv_pv;
 if (need_odd) {
  inv_pv.assign(Lc, K()), inv_pv[Lc - 1]= K(1);
  Conv::dft(inv_pv.data(), Lc);  // 位置 j の評価点 p で p^{Lc-1} = p^{-1}
 }
 const bool adjacent= ((levels + 2) & 1) != 0;  // ctz(Lc) の奇偶 (even_dft の対の取り方)
 int kk= k;
 for (int t= 0; t < levels; ++t, kk>>= 1) {
  const int mn= kk >> 1, bit= kk & 1;  // 次の段の x の上限と、選ぶ偶奇
  const std::size_t S2= std::size_t(1) << (levels - t);  // 次の段の歩幅
  for (int i= 0; i <= kk; ++i) prow[i]= P[i];  // 今の段の行 0 (上端の巻き付きを外すのに要る)
  Conv::dft(P.data(), Lc), Conv::dft(Q.data(), Lc);
  for (int j= 0; j < Lc; ++j) {
   const int i= adjacent ? (j ^ 1) : (j ^ 2);
   const K qm= Q[i];  // Q(-x) の評価値
   TP[j]= P[j] * qm, TQ[j]= Q[j] * qm;
  }
  Conv::even_dft(TQ.data(), Lc), Conv::idft(TQ.data(), half);  // Q2 の係数 (偶数次の選択)
  if (bit)
   for (int j= 0; j < Lc; ++j) TP[j]*= inv_pv[j];  // 巡回の x^{-1} 倍で奇数次の選択を偶数次に
  Conv::even_dft(TP.data(), Lc), Conv::idft(TP.data(), half);  // P2 の係数
  // 積の行 0 = (P の行 0) x (Q の行 0 = 1) と、巻き付いた上端の和。上端を別に取る。
  for (int j= 0; j <= mn; ++j) prow2[j]= (2 * j + bit) <= kk ? prow[2 * j + bit] : K();
  for (int j= 0; j <= mn; ++j) {
   qtop[j]= TQ[j];
   ptop[j]= TP[j] - prow2[j];
  }
  qtop[0]-= K(1);
  // 次の段の配列: 偶数位置の圧縮の先頭 half 語 (x <= mn のほかは 0) + 上端を index 2m に。
  std::fill(Q.begin(), Q.end(), K()), std::fill(P.begin(), P.end(), K());
  std::copy(TQ.begin(), TQ.begin() + half, Q.begin());
  std::copy(TP.begin(), TP.begin() + half, P.begin());
  for (std::size_t y= 0; y < std::size_t(1) << (t + 1); ++y)
   for (int which= 0; which < 2; ++which) {
    auto& a= which ? P : Q;
    std::fill(a.begin() + std::ptrdiff_t(y * S2 + mn + 1), a.begin() + std::ptrdiff_t((y + 1) * S2), K());
   }
  std::fill(Q.begin(), Q.begin() + std::ptrdiff_t(S2), K()), Q[0]= K(1);
  std::fill(P.begin(), P.begin() + std::ptrdiff_t(S2), K());
  for (int j= 0; j <= mn; ++j) P[j]= prow2[j];
  for (int j= 0; j <= mn; ++j) Q[half + j]= qtop[j];
  for (int j= 0; j <= mn; ++j) P[half + j]= ptop[j];
 }
 // 最終段: x の次数は 0 だけ。y の多項式を取り出す (歩幅 2、上端は index 2m)。
 const int W= std::min(m + 1, n + 1);
 std::vector<K> P0(W), Q0(W);
 for (int j= 0; j < W; ++j) Q0[j]= Q[std::size_t(2) * j], P0[j]= P[std::size_t(2) * j];
 const std::vector<K> iv= fps::inv<Conv>(Q0, n + 1);
 convolve_range<Conv>(P0.data(), W, iv.data(), n + 1, 0, n + 1, res.data());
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
 std::vector<K> A;
 if constexpr (compose_inv_internal::has_transforms<kernel_t<Conv, K>, K>) {
  int levels= 0;
  for (int t= m; t; t>>= 1) ++levels;
  if (m >= 32 && levels <= 18) A= compose_inv_internal::coef_of_fps_pows_doubling<kernel_t<Conv, K>>(fn, m, m);  // 4m <= 2^20
  else A= compose_inv_internal::coef_of_fps_pows_range<Conv>(fn, m, m);
 } else {
  A= compose_inv_internal::coef_of_fps_pows_range<Conv>(fn, m, m);
 }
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
