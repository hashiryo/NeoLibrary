#pragma once
// 等比数列の上の多点評価と補間。
//   multipoint_eval_geometric(c, a, r, m): f(x) = Σ c_i x^i の f(a r^i) (i < m)。
//   interpolate_geometric(y, a, r): f(a r^i) = y_i (i < n) となる n - 1 次以下の f の係数。
// 評価は chirp-z。r^{ij} = r^{C(i+j,2) - C(i,2) - C(j,2)} (C(t,2) = t(t-1)/2) で、
// 指数が整数のまま畳み込み 1 回になる (r の平方根が要らない)。a は先に f の係数へ掛けて 1 に帰着する。
//   f(a r^i) = r^{-C(i,2)} Σ_j (c_j a^j r^{-C(j,2)}) r^{C(i+j,2)}
// 補間は Lagrange を等比の窓で書く。Π_j (X - r^j) の係数は q-二項定理で O(n)、
// 分母 Π_{j≠i}(r^i - r^j) は 1 - r^k の前後の積で O(n)。あとは Σ_i y_i P(X)/(X - r^i) を
// 転置の形 (middle_product と 1 回の畳み込み) でまとめる。手間は O(M(n))。
// 点は相異なること (r = 0 のときは n <= 2、r = 1 のときは n = 1 だけが許される)。
// 核はテンプレート引数 Conv で受け、畳み込みの共通の口に渡す。K は体で、ZMod なら法は素数。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"

namespace geometric_internal {
// 掛け算の依存の鎖を短くするため、累乗の列と前からの積は 4 本の独立な漸化式で作る。
// res[t] = r^t (t < len)
template <class K> std::vector<K> geometric_powers(int len, K r) {
 std::vector<K> res(len);
 K v[4]= {K(1), r, r * r, r * r * r};
 const K step= v[2] * v[2];
 int t= 0;
 for (; t + 4 <= len; t+= 4)
  for (int k= 0; k < 4; ++k) res[t + k]= v[k], v[k]*= step;
 for (int k= 0; t < len; ++t, ++k) res[t]= v[k];
 return res;
}
// res[t] = r^{t(t-1)/2} (t < len)。指数の差は (t+4)(t+3)/2 - t(t-1)/2 = 4t + 6。
template <class K> std::vector<K> triangular_powers(int len, K r) {
 std::vector<K> res(len);
 const K r2= r * r, r3= r2 * r, r4= r2 * r2, r8= r4 * r4, r16= r8 * r8;
 K v[4]= {K(1), K(1), r, r3}, s[4]= {r4 * r2, r4 * r4 * r2, r4 * r4 * r4 * r2, r16 * r2};
 int t= 0;
 for (; t + 4 <= len; t+= 4)
  for (int k= 0; k < 4; ++k) res[t + k]= v[k], v[k]*= s[k], s[k]*= r16;
 for (int k= 0; t < len; ++t, ++k) res[t]= v[k];
 return res;
}
// a[i] を a[0] a[1] ... a[i] に書き換える (0 <= i < n)。
template <class It> void prefix_product(It a, int n) {
 const int q= n / 4;
 for (int i= 1; i < q; ++i)
  for (int k= 0; k < 4; ++k) a[k * q + i]*= a[k * q + i - 1];
 for (int k= 1; k < 4; ++k)
  for (int i= 0; i < q; ++i) a[k * q + i]*= a[k * q - 1];
 for (int i= std::max(1, 4 * q); i < n; ++i) a[i]*= a[i - 1];
}
}  // namespace geometric_internal

// f(x) = Σ_{i<n} c_i x^i の f(a r^i) (i < m)。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> multipoint_eval_geometric(const std::vector<K>& c, K a, K r, int m) {
 const int n= int(c.size());
 std::vector<K> res(m, K());
 if (m == 0 || n == 0) return res;
 if (r == K()) {  // r = 0: f(a), f(0), f(0), ...
  K fa= K(), pw= K(1);
  for (int i= 0; i < n; ++i) fa+= c[i] * pw, pw*= a;
  res[0]= fa;
  for (int i= 1; i < m; ++i) res[i]= c[0];
  return res;
 }
 using namespace geometric_internal;
 std::vector<K> f(c);
 K pw= K(1);
 for (int i= 0; i < n; ++i) f[i]*= pw, pw*= a;  // a を 1 に帰着
 const std::vector<K> A= triangular_powers(n + m - 1, r);
 const std::vector<K> B= triangular_powers(std::max(n, m), r.inv());
 // h_i = Σ_j f_j B_j A_{i+j} を middle_product で取る (反転した積の [n-1, n+m-1) だけ計算するので、
 // 全体の積 (2n + m) より変換が短い)。
 std::vector<K> g(n);
 for (int i= 0; i < n; ++i) g[i]= f[i] * B[i];
 const std::vector<K> h= middle_product<Conv>(A, g);
 for (int i= 0; i < m; ++i) res[i]= h[i] * B[i];
 return res;
}

// f(a r^i) = y_i (i < n) となる n - 1 次以下の f の係数。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> interpolate_geometric(const std::vector<K>& y, K a, K r) {
 const int n= int(y.size());
 if (n == 0) return {};
 if (n == 1) return {y[0]};
 if (r == K()) {
  // 点は a と 0 (a = 0 や n >= 3 では重なるので、その入力は来ない)。
  assert(n == 2 && a != K());
  std::vector<K> f(2);
  f[0]= y[1], f[1]= (y[0] - y[1]) / a;
  return f;
 }
 assert(r != K(1) || n == 1);
 using namespace geometric_internal;
 const K ir= r.inv();
 // POW[t] = r^t、tPOW[t] = r^{t(t-1)/2}、itPOW は r を ir に替えた tPOW。
 const std::vector<K> POW= geometric_powers(n + 1, r), tPOW= triangular_powers(2 * n - 1, r), itPOW= triangular_powers(n, ir);
 // S[i] = Π_{k=1..i} (1 - r^k) と、その逆数 (S[i] != 0 は点の相異性から。Sn は 0 になりうる)。
 std::vector<K> S(n, K(1)), iS(n);
 for (int i= 1; i < n; ++i) S[i]= K(1) - POW[i];
 prefix_product(S.begin(), n);
 iS[n - 1]= S[n - 1].inv();
 for (int i= n - 2; i >= 0; --i) iS[i]= K(1) - POW[i + 1];
 prefix_product(iS.rbegin(), n);
 const K Sn= S[n - 1] * (K(1) - POW[n]);
 std::vector<K> w(n);
 for (int i= 0; i < n; ++i) {
  w[i]= y[i] * tPOW[n - 1 - i] * itPOW[n - 1] * iS[i] * iS[n - 1 - i];
  if (i & 1) w[i]= -w[i];
 }
 for (int i= 0; i < n; ++i) w[i]*= itPOW[i];
 std::vector<K> f= middle_product<Conv>(tPOW, w);
 for (int i= 0; i < n; ++i) f[i]*= itPOW[i];
 // g = Π_i (1 - r^i X) の X^n を落としたもの (r^n = 1 のときは 1)。
 std::vector<K> g(n, K());
 g[0]= K(1);
 for (int i= 1; i < n; ++i) {
  g[i]= tPOW[i] * Sn * iS[i] * iS[n - i];
  if (i & 1) g[i]= -g[i];
 }
 f= convolve<Conv>(f, g);
 f.resize(n);
 std::reverse(f.begin(), f.end());
 const std::vector<K> ia= geometric_powers(n, a.inv());
 for (int i= 0; i < n; ++i) f[i]*= ia[i];  // a を戻す
 return f;
}
