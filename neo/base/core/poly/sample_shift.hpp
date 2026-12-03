#pragma once
// 標本点のずらし。y_i = f(i) (0 <= i < n、f は n-1 次以下) から f(c), f(c+1), ..., f(c+m-1) を求める。
// Lagrange の形 f(x) = P(x) Σ_i a_i/(x-i) (P(x) = Π_j (x-j)、a_i = y_i (-1)^{n-1-i}/(i! (n-1-i)!)) を、
// a と 1/(c-n+1+k) の 1 回の畳み込みと、P(c+j) の窓の積で作る。手間は O(M(n + m)) で、M は畳み込みの手間。
// c+j が標本点 (0 <= i < n) に重なるところは P(c+j) = 0 で割り算が壊れるので、f(c+j) = y_i をそのまま返す。
// v_k = c-(n-1)+k (k < n+m-1) の逆数と P の窓の積は、0 を 1 に置き換えた前積と 1 回の逆数でまとめて作る。
// 核はテンプレート引数 Conv で受け、畳み込みの共通の口 (convolve.hpp) の convolve_range に渡す。
// K は体で、ZMod なら法は素数。1/i を使うので、i < n は法より小さいこと。
//
// 等差の標本点での評価と補間。sample_points_eval は f の係数から f(0), f(1), ..., f(n-1) を作り、
// sample_points_interpolate はその n 個の値から n-1 次以下の f の係数に戻す。
// どちらも階乗の冪の基底 x^{(k)} = x (x-1) ... (x-k+1) を経由する。
// f = Σ c_k x^{(k)} のとき f(j) = j! Σ_{k<=j} c_k / (j-k)! なので、値との行き来は 1/(k!) との畳み込み 1 回でできる。
// 単項式の基底との行き来は分割統治で、手間は O(M(n) log n)。
// 法は ZMod で、n は法より小さいこと (階乗の逆元が要る)。
#include <algorithm>
#include <cassert>
#include <utility>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/newton_basis.hpp"

namespace sample_points_shift_internal {
// 0 を 1 に置き換えて、まとめて逆数を作る。
template <class K> std::vector<K> batch_inverse(const K* v, int n) {
 std::vector<K> pre(n + 1);
 pre[0]= K(1);
 for (int i= 0; i < n; ++i) pre[i + 1]= pre[i] * (v[i] == K() ? K(1) : v[i]);
 std::vector<K> res(n);
 K t= pre[n].inv();
 for (int i= n - 1; i >= 0; --i) {
  const K x= (v[i] == K() ? K(1) : v[i]);
  res[i]= t * pre[i];
  t*= x;
 }
 return res;
}

// 区間 [l, r) の (Π_{j<r} (X - p_j)、Σ_{k<r} b_k Π_{j<k} (X - p_j)) を返す (j は l から)。
// 区間の前半と後半に分け、後半の多項式に前半の部分積木を掛けて足す。
// 小さい区間は Horner の形で直接作り、長さ 1 の多項式を大量に作らない。
inline constexpr int NEWTON_PART_NAIVE= 8;
template <class Conv, class K>
std::pair<std::vector<K>, std::vector<K>> newton_part(const std::vector<K>& b, const std::vector<K>& p, int l, int r) {
 const int n= int(b.size());
 if (r - l <= NEWTON_PART_NAIVE) {
  // q = Π (X - p_k)、f = Σ b_k Π_{j<k} (X - p_j) を、Horner の形で直接作る。
  // どちらも 1 本の配列を昇冪で持ち、掛けた次数だけ伸ばす。
  const int len= r - l;
  std::vector<K> q(len + 1, K()), f(len, K());
  q[0]= K(1);
  for (int i= 0, e= 0; i < len; ++i, ++e) {  // q <- q (X - p_k)
   const K pk= l + i < n ? p[l + i] : K();
   q[e + 1]= q[e];
   for (int j= e; j > 0; --j) q[j]= q[j - 1] - q[j] * pk;
   q[0]= -q[0] * pk;
  }
  f[0]= r - 1 < n ? b[r - 1] : K();
  for (int i= len - 2, e= 0; i >= 0; --i, ++e) {  // f <- f (X - p_k) + b_k
   const K pk= l + i < n ? p[l + i] : K(), bk= l + i < n ? b[l + i] : K();
   f[e + 1]= f[e];
   for (int j= e; j > 0; --j) f[j]= f[j - 1] - f[j] * pk;
   f[0]= bk - f[0] * pk;
  }
  return {std::move(q), std::move(f)};
 }
 const int mid= (l + r) >> 1;
 auto [ql, fl]= newton_part<Conv, K>(b, p, l, mid);
 auto [qr, fr]= newton_part<Conv, K>(b, p, mid, r);
 std::vector<K> q= convolve<Conv>(ql, qr);
 std::vector<K> t= convolve<Conv>(ql, fr);
 std::vector<K> f= std::move(fl);
 f.resize(t.size(), K());
 for (int i= 0; i < int(t.size()); ++i) f[i]+= t[i];
 return {std::move(q), std::move(f)};
}

// Newton 基底から単項式の基底へ。b が f = Σ b_i Π_{j<i} (X - p_j) の係数であるとき、f の単項式の係数を返す。
// 手間は O(M(n) log n)。n は 2 の冪に切り上げて、余りの葉は X で埋める (答えの先頭 n 個だけを読む)。
template <class Conv, class K>
std::vector<K> newton_to_monomial(const std::vector<K>& b, const std::vector<K>& p) {
 const int n= int(b.size());
 assert(int(p.size()) == n);
 if (n == 0) return {};
 int s= 1;
 while (s < n) s<<= 1;
 std::vector<K> res= newton_part<Conv, K>(b, p, 0, s).second;
 res.resize(n);
 return res;
}
}  // namespace sample_points_shift_internal

template <class Conv= convolve_internal::Auto, class K>
std::vector<K> sample_points_shift(const std::vector<K>& y, K c, int m) {
 using sample_points_shift_internal::batch_inverse;
 const int n= int(y.size());
 std::vector<K> out(m, K());
 if (m == 0 || n == 0) return out;
 if (n == 1) {
  std::fill(out.begin(), out.end(), y[0]);
  return out;
 }
 // 階乗とその逆数。
 std::vector<K> fact(n), ifact(n);
 fact[0]= K(1);
 for (int i= 1; i < n; ++i) fact[i]= fact[i - 1] * K(i);
 ifact[n - 1]= fact[n - 1].inv();
 for (int i= n - 1; i > 0; --i) ifact[i - 1]= ifact[i] * K(i);
 std::vector<K> a(n);
 for (int i= 0; i < n; ++i) {
  const K ai= y[i] * ifact[i] * ifact[n - 1 - i];
  a[i]= ((n - 1 - i) & 1) ? -ai : ai;
 }
 // v_k = c - (n - 1) + k と、その逆数 (0 の所はあとで上書きするので 0 にしておく)。
 const int sz= n + m - 1;
 std::vector<K> v(sz);
 int z= -1;
 for (int k= 0; k < sz; ++k) {
  v[k]= c + K(k - (n - 1));
  if (v[k] == K()) z= k;
 }
 std::vector<K> b= batch_inverse(v.data(), int(v.size()));
 if (z >= 0) b[z]= K();
 // 1 回の畳み込みで Σ_i a_i/(c+j-i) を作る。
 std::vector<K> sum(m);
 convolve_range<Conv>(a.data(), n, b.data(), sz, n - 1, n - 1 + m, sum.data());
 // P(c+j) は v の窓 [j, j+n-1] の積。
 std::vector<K> pre(sz + 1);
 pre[0]= K(1);
 for (int k= 0; k < sz; ++k) pre[k + 1]= pre[k] * (v[k] == K() ? K(1) : v[k]);
 const std::vector<K> pinv= batch_inverse(pre.data(), m);
 for (int j= 0; j < m; ++j) {
  const bool covered= z >= 0 && j <= z && z <= j + n - 1;
  out[j]= covered ? K() : pre[j + n] * pinv[j] * sum[j];
 }
 // 標本点に重なった所は y をそのまま返す。
 if (z >= 0)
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
 fact[0]= K(1);
 for (int i= 1; i < n; ++i) fact[i]= fact[i - 1] * K(i);
 ifact[n - 1]= fact[n - 1].inv();
 for (int i= n - 1; i > 0; --i) ifact[i - 1]= ifact[i] * K(i);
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
 fact[0]= K(1);
 for (int i= 1; i < n; ++i) fact[i]= fact[i - 1] * K(i);
 ifact[n - 1]= fact[n - 1].inv();
 for (int i= n - 1; i > 0; --i) ifact[i - 1]= ifact[i] * K(i);
 // u_j = y_j / j! に e^{-x} を掛けると、階乗の冪の基底の係数になる (e^{x} の逆数)。
 std::vector<K> u(n), e(n);
 for (int j= 0; j < n; ++j) u[j]= y[j] * ifact[j];
 for (int i= 0; i < n; ++i) e[i]= (i & 1) ? -ifact[i] : ifact[i];
 std::vector<K> c(n);
 convolve_range<Conv>(u.data(), n, e.data(), n, 0, n, c.data());
 // 階乗の冪の基底から単項式の基底へ。
 std::vector<K> p(n);
 for (int i= 0; i < n; ++i) p[i]= K(i);
 return sample_points_shift_internal::newton_to_monomial<Conv, K>(c, p);
}
