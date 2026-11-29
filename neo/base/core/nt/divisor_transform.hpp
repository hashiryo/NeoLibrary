#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/nt/enumerate_primes.hpp"
// 添字 1 から n - 1 が値の配列 (添字 0 は使わない) の上の変換。今の Library の
// number_theory/tables.hpp と同じ名前と口の、関数の集まり。
//   divisor_zeta(a):    a を g(n) = sum_{m | n} a(m) に置き換える
//   divisor_mobius(a):  a(n) = sum_{m | n} h(m) となる h に置き換える
//   multiple_zeta(a):   a を g(n) = sum_{n | m} a(m) に置き換える
//   multiple_mobius(a): a(n) = sum_{n | m} h(m) となる h に置き換える
//   lcm_convolve(a, b): c(n) = sum_{lcm(i, j) = n} a(i) b(j)
//   gcd_convolve(a, b): c(n) = sum_{gcd(i, j) = n} a(i) b(j)
// どれも O(N log log N)。素数は enumerate_primes で 1 回だけ作り、p の倍数の走査は足し算の
// 添字を 2 本進めて掛け算をしない。
namespace divisor_transform_internal {
using u32= unsigned;
// 添字 e に掛かる素数 (e - 1 以下) を昇順に返す。
inline std::vector<u32> primes_below(std::size_t e) {
 if(e < 3) return {};
 assert(e - 1 <= (std::size_t)(u32(-1)));
 return enumerate_primes(u32(e - 1));
}
// f -> g s.t. g(n) = sum_{m | n} f(m)
template <class T> void zeta(const std::vector<u32>& ps, std::vector<T>& a) {
 const std::size_t e= a.size();
 for(u32 p: ps) {
  const std::size_t lim= (e - 1) / p;
  for(std::size_t j= 1, i= p; j <= lim; ++j, i+= p) a[i]+= a[j];
 }
}
// f -> h s.t. f(n) = sum_{m | n} h(m)
template <class T> void mobius(const std::vector<u32>& ps, std::vector<T>& a) {
 const std::size_t e= a.size();
 for(u32 p: ps) {
  std::size_t j= (e - 1) / p, i= j * p;
  for(; j; --j, i-= p) a[i]-= a[j];
 }
}
// f -> g s.t. g(n) = sum_{n | m} f(m)
template <class T> void multiple_zeta(const std::vector<u32>& ps, std::vector<T>& a) {
 const std::size_t e= a.size();
 for(u32 p: ps) {
  std::size_t j= (e - 1) / p, i= j * p;
  for(; j; --j, i-= p) a[j]+= a[i];
 }
}
// f -> h s.t. f(n) = sum_{n | m} h(m)
template <class T> void multiple_mobius(const std::vector<u32>& ps, std::vector<T>& a) {
 const std::size_t e= a.size();
 for(u32 p: ps) {
  const std::size_t lim= (e - 1) / p;
  for(std::size_t j= 1, i= p; j <= lim; ++j, i+= p) a[j]-= a[i];
 }
}
}  // namespace divisor_transform_internal
// a を g(n) = sum_{m | n} a(m) に置き換える。
template <class T> void divisor_zeta(std::vector<T>& a) { divisor_transform_internal::zeta(divisor_transform_internal::primes_below(a.size()), a); }
// a(n) = sum_{m | n} h(m) となる h に置き換える。
template <class T> void divisor_mobius(std::vector<T>& a) { divisor_transform_internal::mobius(divisor_transform_internal::primes_below(a.size()), a); }
// a を g(n) = sum_{n | m} a(m) に置き換える。
template <class T> void multiple_zeta(std::vector<T>& a) { divisor_transform_internal::multiple_zeta(divisor_transform_internal::primes_below(a.size()), a); }
// a(n) = sum_{n | m} h(m) となる h に置き換える。
template <class T> void multiple_mobius(std::vector<T>& a) { divisor_transform_internal::multiple_mobius(divisor_transform_internal::primes_below(a.size()), a); }
// c(n) = sum_{lcm(i, j) = n} a(i) b(j)。短いほうは 0 で埋める。
template <class T> std::vector<T> lcm_convolve(std::vector<T> a, std::vector<T> b) {
 const std::size_t n= std::max(a.size(), b.size());
 a.resize(n), b.resize(n);
 const std::vector<divisor_transform_internal::u32> ps= divisor_transform_internal::primes_below(n);
 divisor_transform_internal::zeta(ps, a), divisor_transform_internal::zeta(ps, b);
 for(std::size_t i= n; i--;) a[i]*= b[i];
 divisor_transform_internal::mobius(ps, a);
 return a;
}
// c(n) = sum_{gcd(i, j) = n} a(i) b(j)。短いほうは 0 で埋める。
template <class T> std::vector<T> gcd_convolve(std::vector<T> a, std::vector<T> b) {
 const std::size_t n= std::max(a.size(), b.size());
 a.resize(n), b.resize(n);
 const std::vector<divisor_transform_internal::u32> ps= divisor_transform_internal::primes_below(n);
 divisor_transform_internal::multiple_zeta(ps, a), divisor_transform_internal::multiple_zeta(ps, b);
 for(std::size_t i= n; i--;) a[i]*= b[i];
 divisor_transform_internal::multiple_mobius(ps, a);
 return a;
}
