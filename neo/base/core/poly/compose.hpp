#pragma once
// 合成 f(g) mod x^n。g の定数項は 0 であること。
// Kinoshita–Li の転置の power projection で、O(M(n) log n) (M は畳み込みの手間)。
// 分母 q_t(x, y) = Π_{j < 2^t} (1 - y g(ω^j x^{1/2^t})) を y について Kronecker 置換で 1 本の配列にし、q_t(x, y) q_t(-x, y) の偶数次の部分を取って q_{t+1}(x, y) = q_t(√x, y) q_t(-√x, y) を作る (x の次数は (n-1)>>t まで)。
// そのあと t = T-1 から 0 まで、q_t を逆向きに掛けて窓を取る転置の段を回すと、f の係数が答えの係数に移る。
// 分母を作る段は 2 本の道を持つ。核が変換の口 (dft、idft、even_dft) を持ち、n >= 32 で 4m <= 2^20 のとき (m は n 以上の最小の 2 の冪) は、変換の値を段から段へ持ち越す倍々の道を通る。
// 核に変換の口が無いとき (Naive に回る法、ntt_friendly でない素数、実行時の法など) と、その外の大きさでは、範囲の積 (convolve_range) だけの道に回す。
// 転置の段はどちらの道でも範囲の積 (convolve_range) で回す。
// 倍々の道の並び: x を下位に置き、index = y * S + x とする。S は 2 の冪で、x の次数は S/2 未満。
// 段 t の配列は長さ Lc = 4m で、y の行は 2^{t+1} 行、歩幅は S_t = 2^{T-t+1}。
// 段 0 は行 0 = 1、行 1 (index S_0 = 2m) = -g である。
// 移ったあとの段は、積の上端の行 (y = 2^{t+1}) が円環で行 0 に巻き付くので「行 0 = 1 + 上端」の形で持ち、移るときに 1 を引いて上端を index 2m に置く。
// 段 t から t+1 へは、Q_t(x) Q_t(-x) の x の偶数次の部分を取る。長さ Lc の円環積の偶数位置を取ると歩幅が半分になり、行が 2 倍になる。
// 変換の上では、Q_t(-x) は評価点の対 (-p) の入れ替え (位置の排他的論理和 1 か 2) で作れ、偶数次の部分は even_dft で長さ半分の変換になる。
// よって 1 段は dft(Lc)、点ごとの積、even_dft(Lc)、idft(2m) の 3 回の変換で済み、次の段の順変換は要らない。
// 範囲の積の道の 2 変数の配列は [x の次数][y の次数] の順に並べ、積は y の次数がはみ出さない間隔 (stride) で 1 変数に潰して取る。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"

namespace compose_internal {
// 核 Conv が K の変換の口 (dft、idft、even_dft) を持つか。持たなければ範囲の積の道に回る。
template <class Conv, class K> constexpr bool has_transforms= requires(K* p) {
 Conv::dft(p, 2), Conv::idft(p, 2), Conv::even_dft(p, 2);
};

// 範囲の積 (convolve_range) だけで回す道。移りは [x][y] の並びで、歩幅は 2^{t+1}+1。
template <class Conv, class K> std::vector<K> compose_range(const std::vector<K>& f, const std::vector<K>& g, int n, int levels) {
 std::vector<K> res(n, K());
 // 分母 q_t。行が x の次数 (0..(n-1)>>t)、列が y の次数 (0..2^t)。q_0 = 1 - y g(x)。
 std::vector<std::vector<K>> qs(levels + 1);
 {
  std::vector<K> q(2 * n, K());
  for (int i= 0; i < n && i < int(g.size()); ++i) q[2 * i + 1]= -g[i];
  q[0]+= K(1);
  qs[0]= std::move(q);
 }
 for (int t= 0; t < levels; ++t) {
  const int mt= (n - 1) >> t, mn= mt >> 1;
  const int cols= (1 << t) + 1, stride= (1 << (t + 1)) + 1;
  const std::vector<K>& q= qs[t];
  std::vector<K> a(mt * stride + cols, K()), b(a.size(), K());
  for (int i= 0; i <= mt; ++i)
   for (int y= 0; y < cols; ++y) {
    a[i * stride + y]= q[i * cols + y];
    b[i * stride + y]= (i & 1) ? -q[i * cols + y] : q[i * cols + y];
   }
  std::vector<K> c(2 * a.size() - 1);
  convolve_range<Conv>(a.data(), int(a.size()), b.data(), int(b.size()), 0, int(c.size()), c.data());
  std::vector<K> next((mn + 1) * stride, K());
  for (int j= 0; j <= mn; ++j)
   for (int y= 0; y < stride; ++y) {
    const int pos= 2 * j * stride + y;
    if (pos < int(c.size())) next[j * stride + y]= c[pos];
   }
  qs[t + 1]= std::move(next);
 }
 // 転置の段。z は t 段で (m_t + 1) 行 × 2^t 列。
 std::vector<K> z(std::size_t(1) << levels, K());
 for (int k= 0; k < n && k < int(f.size()); ++k) z[k]= f[k];
 for (int t= levels - 1; t >= 0; --t) {
  const int mt= (n - 1) >> t, bt= mt & 1, mn= mt >> 1;
  const int w= 1 << (t + 1), cols_q= (1 << t) + 1;
  std::vector<K> r(std::size_t(mt + 1) * w, K());
  for (int j= 0; j <= mn; ++j)
   for (int u= 0; u < w; ++u) r[(2 * j + bt) * w + u]= z[j * w + u];
  const std::vector<K>& q= qs[t];
  const int len_q= mt * w + cols_q;
  std::vector<K> qt(len_q, K());
  for (int i= 0; i <= mt; ++i)
   for (int y= 0; y < cols_q; ++y) qt[i * w + y]= (i & 1) ? -q[i * cols_q + y] : q[i * cols_q + y];
  std::reverse(qt.begin(), qt.end());
  const int cols_new= 1 << t, lo= len_q - 1, hi= mt * w + (cols_new - 1) + len_q;
  std::vector<K> conv(hi - lo);
  convolve_range<Conv>(r.data(), int(r.size()), qt.data(), len_q, lo, hi, conv.data());
  std::vector<K> next(std::size_t(mt + 1) * cols_new, K());
  for (int i= 0; i <= mt; ++i)
   for (int u= 0; u < cols_new; ++u) {
    const int pos= i * w + u;
    if (pos < int(conv.size())) next[std::size_t(i) * cols_new + u]= conv[pos];
   }
  z= std::move(next);
 }
 for (int m= 0; m < n; ++m) res[m]= z[n - 1 - m];
 return res;
}

// 倍々の道。変換の値を段から段へ持ち越す。
template <class Conv, class K> std::vector<K> compose_doubling(const std::vector<K>& f, const std::vector<K>& g, int n, int levels) {
 std::vector<K> res(n, K());
 const int m= 1 << levels, Lc= 4 * m, half= 2 * m;
 // A: 今の段の配列 (長さ Lc)、W: 変換と積の作業 (長さ Lc)。
 std::vector<K> A(Lc, K()), W(Lc, K()), top(std::size_t(m) + 1);
 // 段 0: Q_0 = 1 - y g(x)。行 0 = 1、行 1 (index S_0 = 2m) が -g。
 {
  const std::size_t S0= std::size_t(2) * m;
  A[0]= K(1);
  for (int i= 0; i < n && i < int(g.size()); ++i) A[S0 + i]= -g[i];
 }
 // 転置の段のために、各段の係数を [x][y] の並びでも持つ (qs[t] は行 (n-1)>>t、列 2^t+1)。
 std::vector<std::vector<K>> qs(levels);
 const bool adjacent= ((levels + 2) & 1) != 0;  // ctz(Lc) の奇偶 (even_dft の対の取り方)
 for (int t= 0; t < levels; ++t) {
  const int mt= (n - 1) >> t, mn= (n - 1) >> (t + 1);
  const int cols= (1 << t) + 1;
  const std::size_t S= std::size_t(1) << (levels - t + 1);
  qs[t].assign(std::size_t(mt + 1) * cols, K());
  for (int i= 0; i <= mt; ++i)
   for (int y= 0; y < cols; ++y) qs[t][std::size_t(i) * cols + y]= A[y * S + i];
  if (t + 1 >= levels) break;
  // Q_t(x) Q_t(-x) の x の偶数次の部分を、変換のまま作る。
  Conv::dft(A.data(), Lc);
  for (int i= 0; i < Lc; ++i) {
   const int j= adjacent ? (i ^ 1) : (i ^ 2);
   W[i]= A[i] * A[j];
  }
  Conv::even_dft(W.data(), Lc);
  Conv::idft(W.data(), half);
  // 行 0 は 1 + 上端。上端を top に取り、行 0 を 1 に戻して、上端を index 2m に置く。
  const std::size_t S2= S / 2;
  for (int i= 0; i <= mn; ++i) top[i]= W[i];
  top[0]-= K(1);
  std::fill(A.begin(), A.end(), K());
  std::copy(W.begin(), W.begin() + half, A.begin());
  for (int y= 0; y < (1 << (t + 1)); ++y)  // x の上限より上 (歩幅の余り) は 0 に戻す
   std::fill(A.begin() + std::ptrdiff_t(std::size_t(y) * S2 + mn + 1), A.begin() + std::ptrdiff_t(std::size_t(y + 1) * S2), K());
  std::fill(A.begin() + 1, A.begin() + std::ptrdiff_t(S2), K());  // 行 0 は 1 だけ
  for (int i= 0; i <= mn; ++i) A[half + i]= top[i];
 }
 // 転置の段は範囲の積の道と同じ。
 std::vector<K> z(std::size_t(1) << levels, K());
 for (int k= 0; k < n && k < int(f.size()); ++k) z[k]= f[k];
 for (int t= levels - 1; t >= 0; --t) {
  const int mt= (n - 1) >> t, bt= mt & 1, mn= mt >> 1;
  const int w= 1 << (t + 1), cols_q= (1 << t) + 1;
  std::vector<K> r(std::size_t(mt + 1) * w, K());
  for (int j= 0; j <= mn; ++j)
   for (int u= 0; u < w; ++u) r[(2 * j + bt) * w + u]= z[j * w + u];
  const std::vector<K>& q= qs[t];
  const int len_q= mt * w + cols_q;
  std::vector<K> qt(len_q, K());
  for (int i= 0; i <= mt; ++i)
   for (int y= 0; y < cols_q; ++y) qt[i * w + y]= (i & 1) ? -q[i * cols_q + y] : q[i * cols_q + y];
  std::reverse(qt.begin(), qt.end());
  const int cols_new= 1 << t, lo= len_q - 1, hi= mt * w + (cols_new - 1) + len_q;
  std::vector<K> conv(hi - lo);
  convolve_range<Conv>(r.data(), int(r.size()), qt.data(), len_q, lo, hi, conv.data());
  std::vector<K> next(std::size_t(mt + 1) * cols_new, K());
  for (int i= 0; i <= mt; ++i)
   for (int u= 0; u < cols_new; ++u) {
    const int pos= i * w + u;
    if (pos < int(conv.size())) next[std::size_t(i) * cols_new + u]= conv[pos];
   }
  z= std::move(next);
 }
 for (int k= 0; k < n; ++k) res[k]= z[n - 1 - k];
 return res;
}
}  // namespace compose_internal

// f(g) mod x^n の先頭 n 項。g の定数項は 0。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> compose(const std::vector<K>& f, const std::vector<K>& g, int n) {
 std::vector<K> res(n, K());
 if (n <= 0) return res;
 assert(g.empty() || g[0] == K());  // g(0) = 0
 bool zero= true;
 for (int i= 0; i < n && i < int(g.size()); ++i)
  if (g[i] != K()) zero= false;
 if (zero || f.empty()) {
  res[0]= f.empty() ? K() : f[0];
  return res;
 }
 int levels= 0;
 for (int m= n - 1; m; m>>= 1) ++levels;
 if constexpr (compose_internal::has_transforms<kernel_t<Conv, K>, K>) {
  if (n >= 32 && levels <= 18) return compose_internal::compose_doubling<kernel_t<Conv, K>>(f, g, n, levels);  // 4m <= 2^20
 }
 return compose_internal::compose_range<Conv>(f, g, n, levels);
}
