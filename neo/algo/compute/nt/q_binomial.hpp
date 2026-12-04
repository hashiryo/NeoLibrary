#pragma once
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/nt/factorial.hpp"
// q 二項係数 C(n, k)_q を素数 m で割ったあまりを、q と m を固定して前計算し、1 問 O(1) で答える型。
//   QBinomial<Z> qb(max_n, q);  // Z = ZMod<m>。0 <= q < m、0 <= n <= max_n < m
//   qb(n, k);                   // C(n, k)_q。0 <= k。k > n なら 0
//
// C(n, k)_q = prod_{i=1}^{k} (q^{n-k+i} - 1) / (q^i - 1) で、k > n なら 0。
// q の位数 d (q^d = 1 mod m となる最小の d) を max_n まで探し、
//   d が max_n 以下なら q-Lucas の定理 C(n, k)_q = C(n/d, k/d) * C(n mod d, k mod d)_q
// で大きいほうを普通の二項係数に折る。小さいほうは (q^i - 1) の積の表で引く。d が max_n より大きければ、
// 割る因子が 0 にならないので、同じ表でそのまま引ける。
// q = 1 は普通の二項係数、q = 0 は C(n, k)_0 = 1 (0 <= k <= n)。
// 前計算は O(max_n + log m) で、q^i の表とその逆元の表 (d まで) と、d で折ったあとの普通の階乗の表を持つ。
// q-Lucas の定理は q が原始 d 乗根のときだけ成り立つが、d を位数に取ればその条件は満たされる。
template <class Z> class QBinomial {
 int max_n_;
 Z q_;
 int order_= 0;  // q の位数。max_n までに 1 に戻らなければ 0
 std::vector<Z> qf_, qif_;  // qf_[i] = (q - 1)(q^2 - 1)...(q^i - 1)
 Factorial<Z> ord_;         // 位数で折ったあとの普通の二項係数
 [[gnu::always_inline]] Z choose_q(int n, int k) const { return k < 0 || k > n ? Z() : qf_[n] * qif_[k] * qif_[n - k]; }
 public:
 explicit QBinomial(int max_n, Z q): max_n_(max_n), q_(q) {
  assert(0 <= max_n);
  if(q == Z()) return;
  if(q == Z(1)) {
   order_= 1, ord_.ensure(max_n);
   return;
  }
  // q^i を 1 から掛けていき、1 に戻ったら位数。戻るまでは q^i - 1 を掛けて q の階乗の表にする。
  Z pw= Z(1), plast= Z(1);
  qf_.push_back(Z(1));
  for(int i= 1; i <= max_n; ++i) {
   pw*= q;
   if(pw == Z(1)) {
    order_= i;
    break;
   }
   qf_.push_back(qf_.back() * (pw - Z(1))), plast= pw;
  }
  // 逆元の表は上から下ろしながら作る。plast = q^m (m = qf_.size() - 1)
  qif_.resize(qf_.size()), qif_.back()= qf_.back().inv();
  const Z qinv= q.inv();
  for(std::size_t i= qf_.size() - 1; i; --i, plast*= qinv) qif_[i - 1]= qif_[i] * (plast - Z(1));
  if(order_) ord_.ensure(max_n / order_);
 }
 // C(n, k)_q。0 <= n <= max_n、0 <= k。k > n なら 0 (k は n より大きくてよい)。
 [[gnu::always_inline]] Z operator()(int n, int k) {
  assert(0 <= n && n <= max_n_);
  if(k < 0 || k > n) return Z();
  if(q_ == Z()) return Z(1);
  if(order_ == 1) return ord_.nCr(n, k);
  if(!order_) return choose_q(n, k);
  const int a= n % order_, b= k % order_;
  return b > a ? Z() : ord_.nCr(n / order_, k / order_) * choose_q(a, b);
 }
};
