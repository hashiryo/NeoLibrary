#pragma once
#include <cassert>
#include <vector>
#include "neo/base/core/nt/factorial.hpp"
// 二項係数の前からの和 S(n, k) = Σ_{i=0}^{k} C(n, i) を法 p で求める型。状態 (n, k, S) を持ち、
// (n, k) が動くたびに 1 歩ずつ移すので、1 問あたり O(|Δn| + |Δk|) で答える。
//   BinomialPrefixSum<Z> s(max_n);  // Z = ZMod<p>。0 <= n <= max_n < p
//   s(n, k);                        // S(n, k)。0 <= k <= n (k > n は 2^n)
//
// 移し方は
//   S(n+1, k) = 2 S(n, k) - C(n, k)、  S(n, k+1) = S(n, k) + C(n, k+1)、
//   S(n-1, k) = (S(n, k) + C(n-1, k)) / 2、S(n, k-1) = S(n, k) - C(n, k)、
// 斜めは S(n+1, k+1) = 2 S(n, k) + C(n, k+1)。n と k の両方が増えるときは斜めに動かす (n を先に増やすと
// k が n を追い越す)。
// クエリの k は m = min(k, n-k-1) に折って持つ (S(n, k) = 2^n - S(n, n-k-1))。折ると動く距離が半分になり、
// 答えるときに 2^n から引く。状態は (0, 0, 1) から始める。
// 多数のクエリは、呼ぶ側で (n のブロック, k の昇順と降順の交互) に並べてから順に渡すと、動く距離の合計が
// O((max_n + T) sqrt(max_n)) ほどになる。
template <class Z> class BinomialPrefixSum {
 int max_n_;
 Factorial<Z> fac_;
 std::vector<Z> pow2_;
 Z half_;  // 1/2
 int n_= 0, k_= 0;
 Z value_= Z(1);  // S(0, 0) = 1
 [[gnu::always_inline]] Z binom(int n, int k) { return (unsigned)k <= (unsigned)n ? fac_.nCr(n, k) : Z(); }
 public:
 explicit BinomialPrefixSum(int max_n): max_n_(max_n), fac_(max_n), pow2_(max_n + 1) {
  assert(0 <= max_n);
  half_= Z(2).inv(), pow2_[0]= Z(1);
  for(int i= 1; i <= max_n; ++i) pow2_[i]= pow2_[i - 1] + pow2_[i - 1];
 }
 Z pow2(int n) const { return pow2_[n]; }
 // S(n, k)。直前の呼び出しの (n, k) から 1 歩ずつ動かす。
 Z operator()(int n, int k) {
  assert(0 <= n && n <= max_n_);
  if(k >= n) return pow2_[n];
  if(k < 0) k= 0;
  const bool comp= k > (n - 1) / 2;
  const int m= comp ? n - k - 1 : k;
  // 増える向き: 斜め → n → k。減る向き: k → n
  while(n_ < n && k_ < m) value_= value_ + value_ + binom(n_, k_ + 1), ++n_, ++k_;
  while(n_ < n) value_= value_ + value_ - binom(n_, k_), ++n_;
  while(k_ < m) value_+= binom(n_, k_ + 1), ++k_;
  while(k_ > m) value_-= binom(n_, k_), --k_;
  while(n_ > n) value_= (value_ + binom(n_ - 1, k_)) * half_, --n_;
  return comp ? pow2_[n] - value_ : value_;
 }
};
