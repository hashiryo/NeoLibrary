#pragma once
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/sample_shift.hpp"
// 大きい n の階乗 (法は素数、0 <= n < 法)。n! を B = 2^log_block ごとの積の表 (kB)! で求め、端数は B/2 回までの
// 掛け算で作る。表は (jB + 1)(jB + 2)...(jB + B) を j の次数 B - 1 の多項式とみなし、j = 0..B-1 の値から
// sample_points_shift で j = 0..法/B まで倍々に延ばし、前置積を取って作る。端数 r が B/2 より大きいときは
// (k + 1)B から割り、最後の区画は Wilson の定理 ((法 - 1)! = -1) を使う。1 つの問いの掛け算は B/2 回以下で、
// 割り算を使うときだけ逆元を 1 回取る。前計算は B の準線形と 法/B 個の標本点のずらし 1 回。
// Z は ZMod で、法は 2B より大きい素数。畳み込みの核は使う側で include する (neo/base/core/convolve/ntt.hpp など)。
// Conv で核を選べる。問いが少ないときは B を大きく (2^15)、多いときは小さく (2^11) すると速い。
template <class Z, class Conv= convolve_internal::Auto> class FactorialLarge {
 public:
 explicit FactorialLarge(int log_block= 15): log_block_(log_block) {
  assert(1 <= log_block && log_block < 31);
  const unsigned mod= Z::mod();
  const unsigned B= 1u << log_block_;
  assert(2u * B < mod);
  const int block_num= int(mod >> log_block_);
  block_num_= block_num;
  // f[j] = Π_{k=1}^{2^i - 1} (j 2^i + k) (j = 0..2^i-1)。次数 2^i - 1 の多項式の値。
  std::vector<Z> f{1};
  for(int i= 0; i < log_block_; ++i) {
   const int step= 1 << i;
   const std::vector<Z> g= sample_points_shift<Conv>(f, Z(step), 3 * step);
   std::vector<Z> nf(2 * step);
   for(int j= 0; j < 2 * step; ++j) {
    const Z a= 2 * j < step ? f[2 * j] : g[2 * j - step];
    const Z b= 2 * j + 1 < step ? f[2 * j + 1] : g[2 * j + 1 - step];
    nf[j]= a * b * Z((long long)(2 * j + 1) * step);
   }
   f.swap(nf);
  }
  if(block_num > int(B)) {  // 表が B 項より長いので、残りは標本点のずらし 1 回で作る
   const std::vector<Z> g= sample_points_shift<Conv>(f, Z(B), block_num - int(B));
   f.insert(f.end(), g.begin(), g.end());
  } else {
   f.resize(block_num);
  }
  for(int i= 0; i < block_num; ++i) f[i]*= Z((long long)(i + 1) * B);
  // f[i] = (i B + 1)...(i B + B) になったので、前置積で tbl_[k] = (k B)! にする。
  tbl_.resize(block_num + 1);
  tbl_[0]= Z(1);
  for(int i= 0; i < block_num; ++i) tbl_[i + 1]= tbl_[i] * f[i];
 }
 // 区画の大きさ B = 2^log_block。
 [[gnu::always_inline]] unsigned block_size() const { return 1u << log_block_; }
 // (k B)!。0 <= k <= 法 / B。
 [[gnu::always_inline]] Z block_factorial(unsigned k) const {
  assert(k <= unsigned(block_num_));
  return tbl_[k];
 }
 // 0 <= n < 法。n! を返す。
 [[gnu::always_inline]] Z fact(unsigned n) const {
  const unsigned mod= Z::mod();
  assert(n < mod);
  const unsigned B= 1u << log_block_;
  const unsigned q= n >> log_block_, r= n & (B - 1);
  if(2 * r <= B) {
   Z res= tbl_[q];
   for(unsigned i= 0; i < r; ++i) res*= Z(n - i);
   return res;
  }
  if(q != unsigned(block_num_)) {
   Z res= tbl_[q + 1], den= 1;
   for(unsigned i= 1; i <= B - r; ++i) den*= Z(n + i);
   return res* den.inv();
  }
  // (法 - 1)! = -1 (Wilson の定理)。n より後ろの積で割る。
  Z res= Z(mod - 1), den= 1;
  for(unsigned i= mod - 1; i > n; --i) den*= Z(i);
  return res* den.inv();
 }

 private:
 int log_block_;
 int block_num_;
 std::vector<Z> tbl_;
};
