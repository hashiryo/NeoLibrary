#pragma once
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/algo/compute/nt/factorize.hpp"
#include "neo/base/core/nt/inv_gcd.hpp"
// 法 1 <= m <= 1e9 (合成数可) の二項係数を、前計算 O(Σ p^e) ほどで 1 問 O(log_m n) で返す。
//   BinomialCoefficient binom(m);
//   binom.nCr(n, r);  // 0 <= n <= 1e18、0 <= r
//   binom.nHr(n, r);
//
// m = Π p^e と分け、素数べき p^e ごとに Granville の方法で C(n, r) mod p^e を求めて CRT で束ねる。
// p を取り除いた階乗の表 facts とその逆数の表 ifacts、p 進の桁和の表 ds を持ち、n を pp = p^(e+k) で割りながら桁を見る。
// 割り算は前計算した掛け算とシフトにし、分母は ifacts を掛けるので、問いごとの逆元の計算は無い。
// pp は pre_size 以下の最大の p の冪 (p^e の倍数) で、法が素数 1 つのときは pre_size = 2^20、それ以外は 2^14。
// 表の大きさは p^e に比例するので、素数べきの和 Σ p^e が 1e6 以下であることをコンストラクタで確かめる (法の上限だけを
// 見ると、法が 10^9 に近い素数のときに表が 4 GB になる)。今の Library の BinomialCoefficient と同じ算法で、
// 因数分解に neo の factorize_pairs、逆元に inv_mod を使う。
class BinomialCoefficient {
 // 2^63 未満の x を、決まった d (2 の冪でない) で割る掛け算とシフト。
 struct Divider {
  unsigned long long mul= 0;
  int shift= 0;
  Divider()= default;
  explicit Divider(unsigned long long d): shift(63 - __builtin_clzll(d)) { mul= (unsigned long long)((((unsigned __int128)1) << (64 + shift)) / d) + 1; }
  [[gnu::always_inline]] long long operator()(long long x) const { return (long long)((unsigned long long)(((unsigned __int128)(unsigned long long)x * mul) >> 64) >> shift); }
 };
 struct PrimePower {
  int p, e, pe, pp, q, mask= 0;
  // p = 2 のとき pp と q は 2 の冪なので、割り算をシフトにする。pps = log2(pp)、qs = log2(q)。
  bool two= false;
  int pps= 0, qs= 0;
  Divider by_pp, by_q;          // p が奇数のとき
  unsigned long long barrett= 0;  // pe で割った余りを出す ⌊(2^64 - 1) / pe⌋
  std::vector<unsigned> ppows, facts, ifacts, ds;
  [[gnu::always_inline]] unsigned reduce(unsigned long long a) const {
   const unsigned long long r= a - (unsigned long long)(((unsigned __int128)a * barrett) >> 64) * pe;
   return unsigned(r >= (unsigned long long)pe ? r - pe : r);
  }
  void init(int p_, int e_, std::size_t pre_size) {
   p= p_, e= e_, ppows.assign(e + 1, 1);
   for(int i= 1; i <= e; ++i) ppows[i]= ppows[i - 1] * p;
   for(pp= pe= ppows[e]; std::size_t(pp) * p <= pre_size;) pp*= p;
   q= pp / pe * p, facts.assign(pp, 1);
   // p の倍数を除いた 1..pp-1 の積を、p 進の桁ごとの塊で作る。
   for(int qq= 1, l= pp / p; qq < q; qq*= p, l/= p)
    for(int i= 0; i < l; ++i)
     for(int j= i * p + 1; j < i * p + p; ++j) facts[j * qq]= j;
   barrett= ~0ull / pe;
   // facts[i] は (i! から p の因子を除いたもの)。ifacts には掛ける前の因子を置いておき、後ろから逆数に書き換える。
   ifacts= facts;
   for(int i= 1; i < pp; ++i) facts[i]= reduce((unsigned long long)facts[i - 1] * facts[i]);
   for(unsigned i= pp, c= unsigned(inv_mod(int(facts[pp - 1]), pe)); i--;) {
    const unsigned f= ifacts[i];
    ifacts[i]= c, c= reduce((unsigned long long)c * f);
   }
   mask= facts[pp - 1] == unsigned(pe - 1);  // p = 2 の符号
   // q = p (大きい素数など) なら桁和は桁そのものなので、表は作らない。
   if(q > p) {
    ds.assign(q, 0);
    for(int i= 0; i < pp / pe; ++i)
     for(int j= 0, s= ds[i]; j < p; ++j) ds[i * p + j]= s + j;
   }
   two= p == 2, pps= two ? __builtin_ctz(pp) : 0, qs= two ? __builtin_ctz(q) : 0;
   if(!two) by_pp= Divider(pp), by_q= Divider(q);
  }
  // TWO はテンプレートの定数なので、使わない側の割り算は消える。
  template <bool TWO> [[gnu::always_inline]] long long div_pp(long long x) const {
   if constexpr(TWO) return x >> pps;
   else return by_pp(x);
  }
  template <bool TWO> [[gnu::always_inline]] long long div_q(long long x) const {
   if constexpr(TWO) return x >> qs;
   else return by_q(x);
  }
  // C(n, r) mod p^e。0 <= r <= n。
  // x は桁和の差 (p - 1) × 繰り上がりの数 + (いまの桁からの繰り上がり 0, 1)。(p - 1) e を超えた時点で答えは 0 と決まる。
  // p = 2 は繰り上がりの数が popcount の差で先に出る。
  template <bool TWO> int eval(long long n, long long r) const {
   long long s= n - r, x= 0, sg= 0;
   const long long lim= (long long)e * (p - 1);
   if constexpr(TWO) {
    x= __builtin_popcountll(r) + __builtin_popcountll(s) - __builtin_popcountll(n);
    if(x >= e) return 0;
   }
   unsigned num= 1;
   const unsigned* ds_p= ds.empty() ? nullptr : ds.data();
   for(long long n1, r1, s1; n > 0; n= n1, r= r1, s= s1) {
    n1= div_pp<TWO>(n), r1= div_pp<TWO>(r), s1= div_pp<TWO>(s);
    const long long nr= n - n1 * pp, rr= r - r1 * pp, sr= s - s1 * pp;
    sg+= n1 - r1 - s1;
    // e > 1 なら、次の周は pp でなく q で割った桁から始める (e = 1 では q = pp)。
    if(e > 1) n1= div_q<TWO>(n), r1= div_q<TWO>(r), s1= div_q<TWO>(s);
    if constexpr(!TWO) {
     // 繰り上がりを先に数え、答えが 0 と決まったら積は作らない。
     const long long dn= n - n1 * q, dr= r - r1 * q, ds_= s - s1 * q;
     x+= ds_p ? (long long)ds_p[dr] + ds_p[ds_] - ds_p[dn] : dr + ds_ - dn;
     if(x > lim) return 0;
    }
    // pe <= 1e6 なので、3 つの積は 2^60 に収まる。
    num= reduce((unsigned long long)num * reduce((unsigned long long)facts[nr] * ifacts[rr] * ifacts[sr]));
   }
   if constexpr(!TWO) {
    if(x >= lim) return 0;
    x/= p - 1;
   }
   const int ret= (int)reduce((unsigned long long)num * ppows[x]);
   return (sg & mask) && ret > 0 ? pe - ret : ret;
  }
  int operator()(long long n, long long r) const { return two ? eval<true>(n, r) : eval<false>(n, r); }
 };
 int mod_;
 std::vector<PrimePower> pp_;
 std::vector<int> iprod_;
public:
 explicit BinomialCoefficient(int m, std::size_t pre_size= 1 << 14): mod_(m) {
  assert(1 <= m && m <= 1000000000);
  auto f= factorize_pairs(m);
  int sum= 0;
  for(auto [p, e]: f) {
   int pe= 1;
   for(int i= 0; i < e; ++i) pe*= (int)p;
   sum+= pe;
  }
  assert(sum <= 1000000);
  if(f.size() == 1) pre_size= 1 << 20;
  int prod= 1;
  for(auto [p, e]: f) {
   pp_.emplace_back(), pp_.back().init((int)p, (int)e, pre_size);
   iprod_.push_back(inv_mod(prod, pp_.back().pe));
   prod*= pp_.back().pe;
  }
 }
 // C(n, r) mod m
 int nCr(long long n, long long r) const {
  if(r < 0 || n < r) return 0;
  if(r == 0) return mod_ > 1;
  int ret= 0, prod= 1;
  for(std::size_t i= 0; i < pp_.size(); ++i) {
   const int d= pp_[i].pe;
   ret+= (int)pp_[i].reduce((unsigned long long)(pp_[i](n, r) + d - (int)pp_[i].reduce(ret)) * iprod_[i]) * prod;
   prod*= d;
  }
  return ret;
 }
 // [x^r] (1 - x)^{-n}
 int nHr(long long n, long long r) const { return !r ? mod_ > 1 : nCr(n + r - 1, r); }
};
