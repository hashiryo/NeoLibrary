#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/core/util/simd.hpp"
// 二項係数の前からの和 S(n, k) = Σ_{i=0}^{k} C(n, i) を法 p で求める型。
//   BinomialPrefixSum<Z> s(max_n);  // Z = ZMod<p>。0 <= n <= max_n < p で、p は奇数
//   s(n, k);                        // S(n, k)。k >= n なら 2^n、k < 0 なら 0
//
// n と k が幅 B = sqrt(max_n) の格子の点での値を持ち、いちばん近い格子点 (n0, k0) から 2 回の内積で動く。
//   k の向き: S(n, k) - S(n, k0) = n! Σ_{k0 < i <= k} 1/i! 1/(n-i)!
//   n の向き: S(n, k0) / 2^n - S(n0, k0) / 2^{n0} = -1/k0! Σ_{n0 <= j < n} (j! / 2^{j+1}) 1/(j-k0)!   (S(j+1, k) = 2 S(j, k) - C(j, k) から)
// どちらも長さは B / 2 以下で、和の中に剰余を取る計算が無いので、8 レーンで回る。1 問あたり O(sqrt(max_n)) で、クエリの順は問わない。
// k は S(n, k) = 2^n - S(n, n-k-1) で半分に折る。0 から足すか、真ん中 (値が式で分かる) から引くほうが近ければ、そうする。
// 格子の行 (n0 が同じ点) は、最初に使うときに O(n0) で作る。
// 出典: 格子と内積の形は Library Checker の prefix_sum_of_binomial_coefficient の提出 413328 (sounansya)。
namespace binomial_prefix_sum_internal {
// Σ_{i<n} a[i] b[i]。REV なら Σ_{i<n} a[i] b[-i]。値は法より小さいこと。
template <bool REV, class Z> Z dot(const Z* a, const Z* b, int n) {
 using u64= unsigned long long;
 const auto load= [](const Z* p) { return _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p)); };
 const __m256i order= _mm256_setr_epi32(7, 6, 5, 4, 3, 2, 1, 0), mask= _mm256_set1_epi64x(0xffffffff);
 __m256i lo= _mm256_setzero_si256(), hi= lo;
 int i= 0;
 while (i + 8 <= n) {  // 積は 2^60 未満なので、16 個までは 64 bit に収まる
  __m256i s= _mm256_setzero_si256();
  for (const int e= std::min(n - 7, i + 64); i < e; i+= 8) {
   const __m256i x= load(a + i), y= REV ? _mm256_permutevar8x32_epi32(load(b - i - 7), order) : load(b + i);
   s= _mm256_add_epi64(s, _mm256_add_epi64(_mm256_mul_epu32(x, y), _mm256_mul_epu32(_mm256_srli_epi64(x, 32), _mm256_srli_epi64(y, 32))));
  }
  lo= _mm256_add_epi64(lo, _mm256_and_si256(s, mask)), hi= _mm256_add_epi64(hi, _mm256_srli_epi64(s, 32));
 }
 alignas(32) u64 l[4], h[4];
 _mm256_store_si256(reinterpret_cast<__m256i*>(l), lo), _mm256_store_si256(reinterpret_cast<__m256i*>(h), hi);
 u64 rest= 0;
 for (; i < n; ++i) rest+= u64(a[i].val()) * b[REV ? -i : i].val();
 return Z(h[0] + h[1] + h[2] + h[3]) * Z(u64(1) << 32) + Z(l[0] + l[1] + l[2] + l[3]) + Z(rest);
}
}  // namespace binomial_prefix_sum_internal
template <class Z> class BinomialPrefixSum {
 static_assert(is_zmod_v<Z> && sizeof(Z) == 4);
 int max_n_, b_;
 std::vector<Z> fac_, ifac_, half_, pow2_;                          // i!、1/i!、i! / 2^{i+1}、2^i。どれも法より小さい値で持つ
 mutable std::vector<Z, alloc_internal::AllocNoInit<Z>> grid_;  // 行 r の c 番目 (c <= r) が S(r B, c B) / 2^{r B}
 mutable std::vector<char> ready_;
 static Z canon(Z x) { return Z::raw(x.val()); }
 // Σ_{l <= i < r} C(n, i)
 Z row_sum(int n, int l, int r) const { return fac_[n] * binomial_prefix_sum_internal::dot<true>(ifac_.data() + l, ifac_.data() + n - l, r - l); }
 // Σ_{l <= j < r} C(j, k) / 2^{j+1}。l >= k
 Z column_sum(int k, int l, int r) const { return ifac_[k] * binomial_prefix_sum_internal::dot<false>(half_.data() + l, ifac_.data() + l - k, r - l); }
 const Z* row(int r) const {
  Z* g= grid_.data() + std::size_t(r) * (r + 1) / 2;
  if (ready_[r]) return g;
  ready_[r]= 1;
  const int n= r * b_;
  const Z f= half_[n] + half_[n];
  Z s= Z();  // Σ_{i < c B} 1/i! 1/(n-i)!
  for (int c= 0; c <= r / 2; ++c) {
   const int k= c * b_;
   if (c) s+= binomial_prefix_sum_internal::dot<true>(ifac_.data() + k - b_, ifac_.data() + n - k + b_, b_);
   g[r - c]= Z(1) - s * f, g[c]= (s + ifac_[k] * ifac_[n - k]) * f;
  }
  return g;
 }
public:
 explicit BinomialPrefixSum(int max_n): max_n_(max_n), b_(std::max(1, int(std::sqrt(double(max_n))))), fac_(max_n + 1), ifac_(max_n + 1), half_(max_n + 1), pow2_(max_n + 1) {
  assert(0 <= max_n && (unsigned)max_n < Z::mod());
  const Z h= Z(2).inv();
  fac_[0]= pow2_[0]= canon(Z(1));
  for (int i= 1; i <= max_n; ++i) fac_[i]= canon(fac_[i - 1] * Z(i)), pow2_[i]= canon(pow2_[i - 1] + pow2_[i - 1]);
  ifac_[max_n]= canon(fac_[max_n].inv());
  for (int i= max_n; i; --i) ifac_[i - 1]= canon(ifac_[i] * Z(i));
  Z t= h;
  for (int i= 0; i <= max_n; ++i, t*= h) half_[i]= canon(fac_[i] * t);
  const int rows= max_n / b_ + 1;
  grid_.resize(std::size_t(rows) * (rows + 1) / 2), ready_.assign(rows, 0);
 }
 Z pow2(int n) const { return pow2_[n]; }
 Z operator()(int n, int k) const {
  assert(0 <= n && n <= max_n_);
  if (k >= n) return pow2_[n];
  if (k < 0) return Z();
  const int mid= (n - 1) / 2, m= std::min(k, n - k - 1);
  const int r= std::min((n + b_ / 2) / b_, max_n_ / b_), c= std::min((m + b_ / 2) / b_, r), n0= r * b_, k0= c * b_;
  Z v;
  if (const int d= std::abs(n - n0) + std::abs(m - k0); std::min(m, mid - m) <= d) {
   if (m <= mid - m) v= row_sum(n, 0, m + 1);
   else {  // S(n, mid) は、n が奇数なら 2^{n-1}、偶数なら (2^n - C(n, n/2)) / 2
    v= n & 1 ? pow2_[n - 1] : pow2_[n - 1] - fac_[n] * ifac_[n / 2] * ifac_[n / 2] * Z(2).inv();
    v-= row_sum(n, m + 1, mid + 1);
   }
  } else {
   v= row(r)[c];
   if (n0 < n) v-= column_sum(k0, n0, n);
   else if (const int l= std::max(n, k0); l < n0) v+= column_sum(k0, l, n0);
   v*= pow2_[n];
   if (k0 < m) v+= row_sum(n, k0 + 1, m + 1);
   else if (m < k0) v-= row_sum(n, m + 1, std::min(k0, n) + 1);
  }
  return m == k ? v : pow2_[n] - v;
 }
};
