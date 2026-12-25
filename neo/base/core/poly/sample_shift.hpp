#pragma once
// 標本点のずらし。y_i = f(i) (0 <= i < n、f は n-1 次以下) から f(c), f(c+1), ..., f(c+m-1) を求める。
// Lagrange の形 f(x) = P(x) Σ_i a_i/(x-i) (P(x) = Π_j (x-j)、a_i = y_i (-1)^{n-1-i}/(i! (n-1-i)!)) を、
// a と 1/(c-n+1+k) の 1 回の畳み込みと、P(c+j) の窓の積で作る。手間は O(M(n + m)) で、M は畳み込みの手間。
// c+j が標本点 (0 <= i < n) に重なるところは P(c+j) = 0 で割り算が壊れるので、f(c+j) = y_i をそのまま返す。
// v_k = c-(n-1)+k (k < n+m-1) の 0 を 1 に置き換え、逆数は列ごとの割り算 (elementwise.hpp の div_each、AVX2 の核では 8 レーン) でまとめて作る。
// n+m-1 が法を超えると 0 は複数になるので、convolution から落とすのも y に差し替えるのもその全部について行う。
// P の窓の積は、次の窓で v_{j+n} を掛けて v_j で割る漸化式で作る。
// 核はテンプレート引数 Conv で受け、畳み込みの共通の口 (convolve.hpp) の convolve_range に渡す。
// K は体で、ZMod なら法は素数。1/i を使うので、i < n は法より小さいこと。
//
// 等差の標本点での評価と補間。sample_points_eval は f の係数から f(0), f(1), ..., f(n-1) を作り、
// sample_points_interpolate はその n 個の値から n-1 次以下の f の係数に戻す。
// どちらも階乗の冪の基底 x^{(k)} = x (x-1) ... (x-k+1) を経由する。
// f = Σ c_k x^{(k)} のとき f(j) = j! Σ_{k<=j} c_k / (j-k)! なので、値との行き来は 1/(k!) との畳み込み 1 回でできる。
// 単項式の基底との行き来は newton_basis.hpp の monomial_to_newton と newton_to_monomial で、手間は O(M(n) log n)。
// 法は ZMod で、n は法より小さいこと (階乗の逆元が要る)。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/elementwise.hpp"
#include "neo/base/core/poly/fps.hpp"
#include "neo/base/core/poly/newton_basis.hpp"
#include "neo/base/core/util/running_product.hpp"

template <class Conv= convolve_internal::Auto, class K>
std::vector<K> sample_points_shift(const std::vector<K>& y, K c, int m) {
 const int n= int(y.size());
 std::vector<K> out(m, K());
 if (m == 0 || n == 0) return out;
 if (n == 1) {
  std::fill(out.begin(), out.end(), y[0]);
  return out;
 }
 // 階乗とその逆数。
 std::vector<K> fact(n), ifact(n);
 running_product_internal::factorials(fact.data(), ifact.data(), n);
 std::vector<K> a(n);
 for (int i= 0; i < n; ++i) {
  const K ai= y[i] * ifact[i] * ifact[n - 1 - i];
  a[i]= ((n - 1 - i) & 1) ? -ai : ai;
 }
 // v_k = c - (n - 1) + k (0 になる所は 1 に置き換える) と、その逆数。
 const int sz= n + m - 1;
 std::vector<K> v(sz);
 std::vector<int> zeros;
 for (int k= 0; k < sz; ++k) {
  v[k]= c + K(k - (n - 1));
  if (v[k] == K()) zeros.push_back(k), v[k]= K(1);
 }
 std::vector<K> b(sz, K(1));
 div_each<fps::fps_internal::lanes<Conv, K>>(b.data(), v.data(), sz);
 // 1 回の畳み込みで Σ_i a_i/(c+j-i) を作る。0 に当たる項は落とす (その j は、下で y に差し替える)。
 // n + m - 1 が法を超えると v_k の 0 が複数あるので、すべて落として直す。
 std::vector<K> sum(m);
 for (int z: zeros) b[z]= K();
 convolve_range<Conv>(a.data(), n, b.data(), sz, n - 1, n - 1 + m, sum.data());
 for (int z: zeros) b[z]= K(1);
 // P(c+j) は v の窓 [j, j+n-1] の積。0 の所を 1 にした v で作るので、次の窓は v_{j+n} を掛けて v_j で割ればよい。
 out[0]= running_product_internal::product<K>(n, [&](int k) { return v[k]; });
 running_product_internal::prefix(out.data() + 1, m - 1, out[0], [&](int j) { return v[j + n] * b[j]; });
 for (int j= 0; j < m; ++j) out[j]*= sum[j];
 // 標本点に重なった所は y をそのまま返す。
 for (int z: zeros)
  for (int j= std::max(0, z - n + 1); j <= std::min(m - 1, z); ++j) out[j]= y[n - 1 - z + j];
 return out;
}

// f の係数から、f(0), f(1), ..., f(n-1) の n 個を返す。f は n - 1 次以下。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> sample_points_eval(const std::vector<K>& f, int n) {
 std::vector<K> y(n, K());
 if (n == 0) return y;
 assert(int(f.size()) <= n);
 // 階乗とその逆数。
 std::vector<K> fact(n), ifact(n);
 running_product_internal::factorials(fact.data(), ifact.data(), n);
 // 単項式の基底から、点 0, 1, ..., n-1 の Newton 基底 (階乗の冪の基底) へ。
 std::vector<K> a(n, K()), p(n);
 for (int i= 0; i < int(f.size()); ++i) a[i]= f[i];
 for (int i= 0; i < n; ++i) p[i]= K(i);
 const std::vector<K> c= monomial_to_newton<Conv>(a, p);
 // y_j = j! Σ_{k<=j} c_k/(j-k)! を、1 回の畳み込みで作る。
 std::vector<K> cv(n);
 convolve_range<Conv>(c.data(), n, ifact.data(), n, 0, n, cv.data());
 for (int j= 0; j < n; ++j) y[j]= cv[j] * fact[j];
 return y;
}

// y_i = f(i) (0 <= i < n) の n 個から、n - 1 次以下の f の係数を返す。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> sample_points_interpolate(const std::vector<K>& y) {
 const int n= int(y.size());
 std::vector<K> res(n, K());
 if (n == 0) return res;
 // 階乗とその逆数。
 std::vector<K> fact(n), ifact(n);
 running_product_internal::factorials(fact.data(), ifact.data(), n);
 // u_j = y_j / j! に e^{-x} を掛けると、階乗の冪の基底の係数になる (e^{x} の逆数)。
 std::vector<K> u(n), e(n);
 for (int j= 0; j < n; ++j) u[j]= y[j] * ifact[j];
 for (int i= 0; i < n; ++i) e[i]= (i & 1) ? -ifact[i] : ifact[i];
 std::vector<K> c(n);
 convolve_range<Conv>(u.data(), n, e.data(), n, 0, n, c.data());
 // 階乗の冪の基底から単項式の基底へ。
 std::vector<K> p(n);
 for (int i= 0; i < n; ++i) p[i]= K(i);
 return newton_to_monomial<Conv, K>(c, p);
}
