#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/algebra/dot.hpp"
#include "neo/base/core/util/rng.hpp"
#include "neo/algo/compute/poly/berlekamp_massey.hpp"
// 線形写像 M とベクトル b について、b の M に関する最小多項式 f (f(M) b = 0 を満たす、次数最小の monic な多項式) と、M^k b を求める。
// T は体の元の型 (ZMod など) で、LinMap は std::vector<T> を受けて std::vector<T> を返すもの (ラムダなど)。
// Wiedemann の方法。乱択のベクトル a との内積の列 s_i = a^T M^i b (i < 2n + 2) に Berlekamp–Massey をかけ、f を得る。
// a がクリロフ空間を分けないと f は真の最小多項式を割り切る (1 回あたり法を p、クリロフ空間の次元を d として p^{-d} 程度の確率)。
// そのとき pow の答えも変わりうる。乱択をやり直す口は持たない。
// 多項式は係数を定数項から並べ、poly[degree()] = 1。pow(k) は x^k を poly で割った余り Σ r_i x^i の係数で M^k b = Σ r_i M^i b を組む。
// 余りは、poly を反転した rev(x) = x^L poly(1/x) について、1/rev(x) の係数の窓を上の位から Bostan–Mori で送る O(d^2 log k) の道で求める
// (d は rev の次数。poly(0) = 0 のときだけ L より小さく、x^{k-n+d} と置き場所のずれで吸収する)。
namespace minpoly_internal {
using u64= unsigned long long;
// 末尾の 0 を除いた次数。0 の多項式は -1。
template <class T> [[gnu::always_inline]] inline int degree_of(const std::vector<T>& p) {
 for(int d= int(p.size()) - 1;; --d)
  if(d < 0 || p[d] != T()) return d;
}
// 0 以上 M 未満の一様な乱数の元 (ZMod)。ほかの型は rng() をそのまま型に直す。
template <class T> [[gnu::always_inline]] inline T random_element() {
 if constexpr(is_zmod_v<T>) return T(rng(T::mod()));
 else return T(rng());
}
// 0 でない乱数の元。法が 1 なら 0。
template <class T> [[gnu::always_inline]] inline T random_nonzero() {
 if constexpr(is_zmod_v<T>) {
  if(T::mod() <= 1) return T();
  T x;
  do x= T(rng(T::mod()));
  while(x == T());
  return x;
 } else {
  T x= T(rng());
  if(x == T()) x= T(1);
  return x;
 }
}
// 0 でない乱数のベクトル。成分は 0 も含めて一様に選び、全部 0 にならないようにする (法が 1 なら全部 0)。
// 法が 2 でも全成分 1 に固定されず、a の選び直しが効く。
template <class T> std::vector<T> random_nonzero_vector(std::size_t n) {
 std::vector<T> v(n);
 bool any= false;
 for(auto& x: v) {
  x= random_element<T>();
  any|= x != T();
 }
 if(!any && n) v[0]= T(1);
 return v;
}
template <class T> [[gnu::always_inline]] inline T dot(const std::vector<T>& x, const std::vector<T>& y) {
 if constexpr(is_zmod_v<T>) return ::dot(x, y);
 T s= T();
 for(std::size_t i= 0, n= x.size(); i < n; ++i) s+= x[i] * y[i];
 return s;
}
// q (q[0] = 1、次数 d) について、1/q(x) の係数 s_t = [x^t] 1/q(x) の窓 w[j] = s_{k + 1 - d + j} (j < d、t < 0 の s_t は 0) を返す。
// x^k を最小多項式で割った余りは、この窓から組める (x_pow_mod)。Bostan–Mori を k の上の位から回し、
// q(x) q(-x) = V(x^2) と k を半分にしていく。
template <class T> std::vector<T> bostan_mori_msb(const std::vector<T>& q, u64 k) {
 const int d= degree_of(q);
 assert(d >= 0);
 assert(q[0] != T());
 std::vector<T> ret(std::max(d, 1));
 if(k == 0) {
  ret.back()= T(1);
  return ret;
 }
 std::vector<T> v(d + 1);
 for(int i= 0; i <= d; i+= 2)
  for(int j= 0; j <= d; j+= 2) v[(i + j) >> 1]+= q[i] * q[j];
 for(int i= 1; i <= d; i+= 2)
  for(int j= 1; j <= d; j+= 2) v[(i + j) >> 1]-= q[i] * q[j];
 auto w= bostan_mori_msb(v, k >> 1);
 for(int i= 2 * d - 1 - int(k & 1); i >= d; i-= 2)
  for(int j= 0; j <= d; j+= 2) ret[i - d]+= q[j] * w[(i - j) >> 1];
 for(int i= 2 * d - 1 - int(!(k & 1)); i >= d; i-= 2)
  for(int j= 1; j <= d; j+= 2) ret[i - d]-= q[j] * w[(i - j) >> 1];
 return ret;
}
}  // namespace minpoly_internal
template <class T, class LinMap> class MinimalPolynomial {
 std::size_t n_;
 int dg_;
 std::vector<std::vector<T>> bs_;
 std::vector<T> poly_, rev_;
 // k >= n のとき、M^k b = Σ r[i] M^i b の係数 r を返す。
 std::vector<T> x_pow_mod(minpoly_internal::u64 k) const {
  assert(k >= n_);
  std::vector<T> ret(n_);
  const std::vector<T> u= minpoly_internal::bostan_mori_msb(rev_, k - n_ + minpoly_internal::u64(dg_));
  for(int i= dg_; i--;)
   for(int j= i + 1; j--;) ret[n_ - 1 - std::size_t(i)]+= u[j] * rev_[i - j];
  return ret;
 }
public:
 // M と b から最小多項式を求める。M は b を 2n + 1 回写す (LinMap の呼び出しは 2n + 1 回)。
 MinimalPolynomial(const LinMap& M, std::vector<T> b): n_(b.size()), dg_(0), bs_(n_) {
  const std::vector<T> a= minpoly_internal::random_nonzero_vector<T>(n_);
  std::vector<T> v((n_ + 1) << 1);
  for(std::size_t i= v.size(), j= 0;; b= M(b)) {
   if(j < n_) bs_[j]= b;
   v[j++]= minpoly_internal::dot(a, b);
   if(--i == 0) break;
  }
  rev_= berlekamp_massey(v);
  for(auto& x: rev_) x= T() - x;  // 単項の - を持たない型 (GF2p64 など) のため
  rev_.insert(rev_.begin(), T(1));
  poly_.assign(rev_.rbegin(), rev_.rend());  // 最小多項式 (度数は BM の次数 L)
  dg_= minpoly_internal::degree_of(rev_);   // 反転多項式の次数 d。定数項が 0 のとき L より小さい
  rev_.resize(dg_ + 1);
 }
 // M^k b。
 std::vector<T> pow(minpoly_internal::u64 k) const {
  if(n_ == 0) return std::vector<T>();
  if(k < n_) return bs_[k];
  const std::vector<T> r= x_pow_mod(k);
  std::vector<T> ret(n_);
  for(std::size_t i= 0; i < n_; ++i) {
   T s= r[0] * bs_[0][i];
   for(std::size_t j= 1; j < n_; ++j) s+= r[j] * bs_[j][i];
   ret[i]= std::move(s);
  }
  return ret;
 }
 // 最小多項式の x^k の係数 (定数項が 0)。
 [[gnu::always_inline]] const T& operator[](std::size_t k) const { return poly_[k]; }
 [[gnu::always_inline]] auto begin() const { return poly_.begin(); }
 [[gnu::always_inline]] auto end() const { return poly_.end(); }
 [[gnu::always_inline]] std::size_t degree() const { return poly_.size() - 1; }
};
// 線形写像 M (n × n の行列をベクトルに掛けるもの) の行列式。乱択の対角行列 D を右から掛けた M D の最小多項式 f の定数項から、
// det(M D) = (-1)^n f(0)、det(M) = det(M D) / det(D) で求める。乱択がはずれると、M が正則でも 0 やほかの値を返しうる
// (1 回あたり n^2 / p 程度)。返す値の確かさが要るときは、呼ぶ側でやり直す。
template <class T, class LinMap> T linear_map_det(const LinMap& M, int n) {
 const std::vector<T> b= minpoly_internal::random_nonzero_vector<T>(n);
 std::vector<T> D(n);
 for(auto& x: D) x= minpoly_internal::random_nonzero<T>();
 auto f= [&](std::vector<T> a) {
  for(int i= n; i--;) a[i]*= D[i];
  return M(a);
 };
 T ret= MinimalPolynomial(f, b)[0], den= T(1);
 if(n & 1) ret= T() - ret;
 for(const auto& x: D) den*= x;
 return ret / den;
}
