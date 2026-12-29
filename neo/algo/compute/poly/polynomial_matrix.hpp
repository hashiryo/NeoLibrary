#pragma once
// 多項式を成分に持つ行列の積 M(k - 1) M(k - 2) ... M(0) を、値ベースの baby-step giant-step (Bostan–Gaudry–Schost) で求める。
//   m[i][j] が M の (i, j) 成分の係数の列 (次数は自由)。戻り値は d x d の行列 (K の値)。
// ブロック多項式 F_t(X) = M(X + t - 1) M(X + t - 2) ... M(X) を係数では作らず、等差数列 X = v j 上の値を持って倍々にする。
//   F_{2t}(X) = F_t(X + t) F_t(X) で倍々にし、F_{2t}(v j) の残りの半分 (deg が増える分) も標本点のずらしで作る。
// 最後に v 個ずつまとめた積を j の昇順に G * ret の形で掛け、k を超える端数は M(i) を直接評価して左に掛ける。
// 手間は v = Θ(sqrt(k / deg)) として O(d^2 M(deg v) + d^3 deg v) で、M は畳み込みの手間。
// 核はテンプレート引数 Conv で受け、標本点のずらし (sample_shift.hpp) に渡す。K は体で、ZMod なら法は素数。
// 標本点の数 deg v + 1 は法より小さいこと (1/j! を使う)。k < 法を想定する (k が法以上のときは v が法に近くなる)。
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/sample_shift.hpp"

namespace polynomial_matrix_internal {
// d x d の行列。e は行が先の 1 本の配列。
template <class K> struct Mat {
 int d= 0;
 std::vector<K> e;
 Mat()= default;
 explicit Mat(int d_): d(d_), e(std::size_t(d_) * d_, K()) {}
 K& operator()(int i, int j) { return e[std::size_t(i) * d + j]; }
 const K& operator()(int i, int j) const { return e[std::size_t(i) * d + j]; }
};
// f(x) の Horner 評価。
template <class K> K eval(const std::vector<K>& f, K x) {
 K r= K();
 for (int i= int(f.size()) - 1; i >= 0; --i) r= r * x + f[i];
 return r;
}
// A B。
template <class K> Mat<K> mul(const Mat<K>& a, const Mat<K>& b) {
 const int d= a.d;
 Mat<K> c(d);
 for (int i= 0; i < d; ++i)
  for (int l= 0; l < d; ++l) {
   const K x= a(i, l);
   if (x == K()) continue;
   for (int j= 0; j < d; ++j) c(i, j)+= x * b(l, j);
  }
 return c;
}
}  // namespace polynomial_matrix_internal

// M(k - 1) M(k - 2) ... M(0)。k = 0 なら単位行列。
template <class Conv= convolve_internal::Auto, class K>
std::vector<std::vector<K>> polynomial_matrix_prod(const std::vector<std::vector<std::vector<K>>>& m, unsigned long long k) {
 using namespace polynomial_matrix_internal;
 using polynomial_matrix_internal::Mat, polynomial_matrix_internal::mul;  // 利用者が先に書いた同じ名前と、あいまいにしない
 const int d= int(m.size());
 assert((d == 0 || int(m[0].size()) == d));
 for (int i= 0; i < d; ++i) assert(int(m[i].size()) == d);
 auto to_nested= [](const Mat<K>& a) {
  std::vector<std::vector<K>> r(a.d, std::vector<K>(a.d));
  for (int i= 0; i < a.d; ++i)
   for (int j= 0; j < a.d; ++j) r[i][j]= a(i, j);
  return r;
 };
 if (d == 0) return {};
 if (k == 0) {
  Mat<K> id(d);
  for (int i= 0; i < d; ++i) id(i, i)= K(1);
  return to_nested(id);
 }
 int deg= 1;
 for (int i= 0; i < d; ++i)
  for (int j= 0; j < d; ++j) deg= std::max(deg, int(m[i][j].size()) - 1);
 // v は deg v^2 >= k かつ v <= k を満たす 2 の冪 (小さすぎても大きすぎても遅くなるので平方根の近く)。
 // std::sqrt の切り捨てを先にしてから 2 の冪に上げるので、v <= 2 sqrt(ceil(k / deg)) に収まる。
 unsigned long long v= 1;
 for (unsigned long long s= (unsigned long long)std::sqrt((double)((k + deg - 1) / deg)); v < s;) v<<= 1;
 const K iv= K(v).inv();
 // G[t] = F_1(v t) = M(v t) (t = 0..deg)。F_t は deg t 次の多項式なので、標本点は deg t + 1 個で足りる。
 std::vector<Mat<K>> G(deg + 1, Mat<K>(d));
 for (int t= 0; t <= deg; ++t) {
  const K x= K(v * (unsigned long long)t);
  for (int i= 0; i < d; ++i)
   for (int j= 0; j < d; ++j) G[t](i, j)= eval(m[i][j], x);
 }
 // 標本値を len 個ずらして、F_w の値を (deg w 次以下の多項式として) c ずらした所に作る。
 const auto shift= [&](const std::vector<Mat<K>>& A, K c, int len) {
  std::vector<Mat<K>> H(len, Mat<K>(d));
  std::vector<K> g(A.size()), h;
  for (int e= 0; e < d * d; ++e) {
   for (std::size_t t= 0; t < A.size(); ++t) g[t]= A[t].e[e];
   h= sample_points_shift<Conv>(g, c, len);
   for (int t= 0; t < len; ++t) H[t].e[e]= h[t];
  }
  return H;
 };
 // w から 2w へ倍々にする。G[t] = F_w(w t) を G[t] = F_{2w}(w t) に直し、F_{2w} の残りの半分を後ろに足す。
 for (unsigned long long w= 1; w < v; w<<= 1) {
  const int len= int(deg * w);
  // F_w(v (deg w + 1 + i)) (i < len) を 2 通りにずらして作る (X と X + w)。
  auto a= shift(G, (K(v) * K(deg) * K(w) + K(v)) * iv, len);
  auto b= shift(G, (K(v) * K(deg) * K(w) + K(v) + K(w)) * iv, len);
  for (int i= 0; i < len; ++i) a[i]= mul(b[i], a[i]);  // F_{2w}(v (deg w + 1 + i))
  auto c= shift(G, K(w) * iv, len + 1);                // F_w(w + v i)
  for (int i= 0; i <= len; ++i) G[i]= mul(c[i], G[i]);  // F_{2w}(v i)
  G.insert(G.end(), a.begin(), a.end());
 }
 // v 個ずつまとめた積を j の順に掛け、端数は直接評価して掛ける。
 Mat<K> ret= G[0];
 const unsigned long long e= std::min<unsigned long long>(k / v, G.size());
 for (unsigned long long i= 1; i < e; ++i) ret= mul(G[i], ret);
 for (unsigned long long i= e * v; i < k; ++i) {
  Mat<K> mt(d);
  for (int j= 0; j < d; ++j)
   for (int l= 0; l < d; ++l) {
    const K x= eval(m[j][l], K(i));
    if (x == K()) continue;
    for (int p= 0; p < d; ++p) mt(j, p)+= x * ret(l, p);
   }
  ret= std::move(mt);
 }
 return to_nested(ret);
}
