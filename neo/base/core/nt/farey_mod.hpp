#pragma once
#include <cassert>
#include <cstdint>
#include <vector>
#include "neo/base/core/nt/log_table.hpp"
// 素数 p (< 2^30) を固定して、前計算のあと逆元と冪を O(1) で返す (maspy の 1 問 O(1) の方法)。
//
// 逆元: x ≡ num / den (mod p) で |num| <= L、den < 2^16 となる分数を、x / p を NB 個に区切った区画ごとの
// Farey の表 (Stern-Brocot の中間数で埋める) で引き、x^{-1} = den · num^{-1} とする。|num| <= L の逆元は
// 先に線形の漸化式で作っておく。前計算は O(L + NB)、1 問は区画を 1 回引くだけ。
//
// 冪: 原始根 g を固定して log の表を作り、a^e = g^{e log a} とする。log の表の作り方は
// neo/base/core/nt/log_table.hpp にあり、DiscreteLogTable と共有する。原始根はコンストラクタに渡すこともできる
// (渡さないときは p - 1 の試し割りで求める)。g^x は 2^15 ずつの 2 段の表で引く。
// 前計算は O(p^{2/3} log p)、1 問は表を 2 回引くだけ。
// p が小さい (2 · 10^6 未満) ときは、g の冪をたどって全部の log と逆元を表にする。
//
// どちらも p が素数であることは確かめない。法は 2 <= p < 2^30。p = 2 も受ける。
namespace farey_mod_internal {
using u32= unsigned;
using i32= int;
using u64= unsigned long long;
using u128= unsigned __int128;

constexpr u32 DIRECT= 2000000;  // これ未満の法は全部の表にする
constexpr u32 POW_BITS= 15;  // g^x の表の 1 段の幅
constexpr u32 POW_MASK= (1u << POW_BITS) - 1;

// 原始根。p は 3 以上の素数。
inline u32 primitive_root(u32 p) {
 u32 m= p - 1;
 std::vector<u32> qs;
 for(u32 q= 2; u64(q) * q <= m; ++q)
  if(m % q == 0) {
   qs.push_back(q);
   do m/= q;
   while(m % q == 0);
  }
 if(m > 1) qs.push_back(m);
 auto pow_mod= [p](u64 b, u64 e) {
  u64 r= 1;
  for(; e; e>>= 1, b= b * b % p)
   if(e & 1) r= r * b % p;
  return u32(r);
 };
 for(u32 g= 2; g < p; ++g) {
  bool ok= true;
  for(u32 q: qs)
   if(pow_mod(g, (p - 1) / q) == 1) {
    ok= false;
    break;
   }
  if(ok) return g;
 }
 return 1;
}

// p - 1 の素因数 q ごとに g^{(p-1)/q} != 1 を確かめる。p は 3 以上の素数。
inline bool is_primitive_root(u32 p, u32 g) {
 u32 m= p - 1;
 auto pow_mod= [p](u64 b, u64 e) {
  u64 r= 1;
  for(; e; e>>= 1, b= b * b % p)
   if(e & 1) r= r * b % p;
  return u32(r);
 };
 for(u32 q= 2; u64(q) * q <= m; ++q)
  if(m % q == 0) {
   if(pow_mod(g, (p - 1) / q) == 1) return false;
   do m/= q;
   while(m % q == 0);
  }
 return m == 1 || pow_mod(g, (p - 1) / m) != 1;
}
}  // namespace farey_mod_internal

// 素数 p (< 2^30) の逆元を O(1) で返す。p が素数であることは確かめない。
class FareyInverse {
 using u32= farey_mod_internal::u32;
 using i32= farey_mod_internal::i32;
 u32 p= 0, lim= 0;
 bool direct= false;
 log_table_internal::Mont M;
 log_table_internal::FareyTable ft;
 std::vector<u32> frac, inv_tab;
public:
 explicit FareyInverse(unsigned p_) {
  using namespace farey_mod_internal;
  using farey_mod_internal::u64;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
  assert(2 <= p_ && p_ < (1u << 30));
  p= p_, direct= p_ < DIRECT;
  if(p_ == 2) {
   inv_tab.assign(2, 0), inv_tab[1]= 1;
   return;
  }
  M= log_table_internal::Mont(p_);
  if(direct) {
   inv_tab.assign(p_, 0), inv_tab[1]= 1;
   for(u32 i= 2; i < p_; ++i) inv_tab[i]= u32(p_ - u64(p_ / i) * inv_tab[p_ % i] % p_);
   return;
  }
  frac.resize(log_table_internal::NB);
  ft.build(p_, frac.data(), log_table_internal::log_limit(p_), true), lim= ft.lim;
  inv_tab.assign(lim + 1, 0), inv_tab[1]= 1;
  for(u32 i= 2; i <= lim; ++i) inv_tab[i]= u32(p_ - u64(p_ / i) * inv_tab[p_ % i] % p_);
  for(u32 i= 1; i <= lim; ++i) inv_tab[i]= M.to(inv_tab[i]);
 }
 // x^{-1} (1 <= x < p)
 [[gnu::always_inline]] u32 inv(u32 x) const {
  using namespace farey_mod_internal;
  assert(1 <= x && x < p);
  if(direct) return inv_tab[x];
  const u32 f= ft.at(x), den= f & 0xffff;
  const i32 num= i32(den * x - (f >> 16) * p);
  const u32 s= u32(num >> 31), an= (u32(num) ^ s) - s;
  const u32 r= M.norm(M.mul(den, inv_tab[an]));
  return num < 0 ? p - r : r;
 }
};

// 素数 p (< 2^30) の冪を O(1) で返す。p が素数であることは確かめない。
class FareyPow {
 using u32= farey_mod_internal::u32;
 using i32= farey_mod_internal::i32;
 using u64= farey_mod_internal::u64;
 using u128= farey_mod_internal::u128;
 u32 p= 0, pm1= 0, halfp= 0, lim= 0;
 u64 recip= 0;  // floor(2^64 / (p - 1))
 bool direct= false;
 log_table_internal::Mont M;
 log_table_internal::FareyTable ft;
 std::vector<u32> frac, dl;
 std::vector<u32> pow0, pow1;
 [[gnu::always_inline]] u32 log_of(u32 a) const {
  using namespace farey_mod_internal;
  if(direct) return dl[a];
  const u32 f= ft.at(a), den= f & 0xffff;
  const i32 num= i32(den * a - (f >> 16) * p);
  const u32 s= u32(num >> 31), an= (u32(num) ^ s) - s;
  u32 r= dl[an] + (halfp & s) + pm1 - dl[den];
  if(r >= pm1) r-= pm1;
  if(r >= pm1) r-= pm1;
  return r;
 }
 // x < 2^60 を法 p - 1 に落とす。割り算の代わりに floor(2^64 / (p - 1)) を掛けて上位を取る
 // (誤差は 1 未満なので、q は floor(x / (p - 1)) かその 1 つ下で、1 回引けば収まる)。
 [[gnu::always_inline]] u32 reduce_mod_pm1(u64 x) const {
  const u64 r= x - u64((u128)x * recip >> 64) * pm1;
  return u32(r >= pm1 ? r - pm1 : r);
 }
 // g が 0 なら原始根を求める。g は 0 か、2 <= g < p の原始根。
 void setup(u32 g) {
  using namespace farey_mod_internal;
  using farey_mod_internal::u64;
  assert(2 <= p && p < (1u << 30));
  pow0.assign(1u << POW_BITS, 0), pow1.assign(1u << POW_BITS, 0);
  if(p == 2) {
   direct= true, dl.assign(2, 0), pow0[0]= pow1[0]= 1;
   return;
  }
  if(g) {
   assert(2 <= g && g < p);
   assert(is_primitive_root(p, g) && "FareyPow: g が原始根でない");
  } else {
   g= primitive_root(p);
  }
  recip= u64(((u128)1 << 64) / pm1);
  M= log_table_internal::Mont(p);
  if(direct) {
   dl.assign(p, 0);
   u32 x= 1;
   for(u32 e= 0; e < pm1; ++e) dl[x]= e, x= u32(u64(x) * g % p);
  } else {
   frac.resize(log_table_internal::NB);
   ft.build(p, frac.data(), log_table_internal::log_limit(p), true), lim= ft.lim;
   dl.assign(lim + 1, 0);
   log_table_internal::build_log(p, g, lim, M, ft, dl.data());
  }
  // pow0 は Montgomery 形 (g^i R)、pow1 は普通の形 (g^{j 2^15})。積は M.mul 1 回で普通の形になる。
  const u32 gm= M.to(g);
  pow0[0]= M.r1;
  for(u32 i= 1; i < (1u << POW_BITS); ++i) pow0[i]= M.mul(pow0[i - 1], gm);
  const u32 g15= M.mul(pow0[(1u << POW_BITS) - 1], gm);  // g^{2^15} (Montgomery 形)
  u32 cur= M.r1;
  for(u32 j= 0; j < (1u << POW_BITS); ++j) pow1[j]= M.from(cur), cur= M.mul(cur, g15);
 }
public:
 explicit FareyPow(unsigned p_): p(p_), pm1(p_ - 1), halfp(p_ / 2), direct(p_ < farey_mod_internal::DIRECT) { setup(0); }
 // 原始根 g を渡す形。g が原始根であることはコンストラクタで確かめる (assert)。
 FareyPow(unsigned p_, unsigned g_): p(p_), pm1(p_ - 1), halfp(p_ / 2), direct(p_ < farey_mod_internal::DIRECT) { setup(g_); }
 // a^e mod p (0 <= a < p、e は 64 bit の任意の値)
 [[gnu::always_inline]] u32 pow(u32 a, unsigned long long e) const {
  using namespace farey_mod_internal;
  using farey_mod_internal::u64;
  assert(a < p);
  if(a == 0) return e ? 0 : 1;
  if(a == 1) return 1;
  if(e == 0) return 1;
  if(e >= pm1) {
   if(e >> 32) e%= pm1;
   else {
    const u64 r= u64(e) - u64((u128)e * recip >> 64) * pm1;
    e= r >= pm1 ? r - pm1 : r;
   }
  }
  const u32 x= reduce_mod_pm1(u64(e) * log_of(a));
  return M.norm(M.mul(pow0[x & POW_MASK], pow1[x >> POW_BITS]));
 }
};
