#pragma once
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#ifdef __linux__
#include <sys/mman.h>
#endif
#include "neo/base/core/nt/log_table.hpp"
// 素数 p と原始根 g を固定して、g^x ≡ a (mod p) となる 0 ≤ x < p - 1 を表で引く (maspy の 1 問 O(1) の方法)。
// a ≡ num / den (mod p) で |num| ≤ L、den < 2^16 となる分数を、a / p を NB 個に区切った区画ごとの Farey の表で
// 引き、log a = log |num| + [num < 0] (p - 1) / 2 - log den とする。Farey の表と log の表の作り方は
// neo/base/core/nt/log_table.hpp にあり、FareyPow と共有する。1 問は表を 2 回引くだけ。
// 表は合わせて 9 MB ほどで、Linux では 2 MB 境界の mmap に置いて huge page を頼む。
// p < M0 なら g の冪を 4 本の鎖でたどって全部の log を表にする。
// procon-judge の yosupo-discrete-logarithm-fixed-mod の 5 回目の dlf5 を写したもの。
namespace discrete_log_table_internal {
using u32= unsigned;
using i32= int;
using u64= unsigned long long;
using u128= unsigned __int128;
constexpr u32 M0= 2000000;
// 0 で埋めた bytes の領域。2 MB 以上なら Linux では 2 MB 境界の mmap に置いて huge page を頼む。
class Zeroed {
 void* p= nullptr;
#ifdef __linux__
 size_t mapped= 0;
#endif
public:
 Zeroed()= default;
 explicit Zeroed(size_t bytes) { alloc(bytes); }
 void alloc(size_t bytes) {
#ifdef __linux__
  constexpr size_t H= size_t(1) << 21;
  if(bytes >= H) {
   const size_t b= (bytes + 4095) & ~size_t(4095);
   void* m= mmap(nullptr, b + H, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
   if(m != MAP_FAILED) {
    char *q= static_cast<char*>(m), *a= reinterpret_cast<char*>((reinterpret_cast<uintptr_t>(q) + H - 1) & ~(H - 1));
    if(a != q) munmap(q, a - q);
    munmap(a + b, q + H - a);
    madvise(a, b, MADV_HUGEPAGE);
    p= a, mapped= b;
    return;
   }
  }
#endif
  p= calloc(bytes ? bytes : 1, 1);
 }
 ~Zeroed() {
#ifdef __linux__
  if(mapped) {
   munmap(p, mapped);
   return;
  }
#endif
  free(p);
 }
 Zeroed(const Zeroed&)= delete;
 Zeroed& operator=(const Zeroed&)= delete;
 u32* get() const { return static_cast<u32*>(p); }
};
}  // namespace discrete_log_table_internal
class DiscreteLogTable {
 using u32= discrete_log_table_internal::u32;
 using i32= discrete_log_table_internal::i32;
 using u64= discrete_log_table_internal::u64;
 using u128= discrete_log_table_internal::u128;
 u32 p, pm1, halfp;
 bool small;
 u64 bk= 0;  // floor(2^64 NB / p)
 discrete_log_table_internal::Zeroed dmem, fmem;
 log_table_internal::FareyTable ft;
 u32 *dl, *fa;
 static u32 lim(u32 p) { return std::max<u32>(1300000, (u32)((u64)p * 13 / 10000 + 1)); }
 void build(u32 g);
public:
 // 2 ≤ p < 2^30 の素数 p と、その原始根 g。p が素数であることは確かめない
 DiscreteLogTable(unsigned p_, unsigned g): p(p_), pm1(p_ - 1), halfp(p_ / 2), small(p_ < discrete_log_table_internal::M0), dl(nullptr), fa(nullptr) {
  assert(2 <= p && p < (1u << 30));
  if(small) {
   dmem.alloc(4 * (size_t)p), dl= dmem.get();
  } else {
   fmem.alloc(4 * (size_t)log_table_internal::NB), fa= fmem.get();  // Zeroed なので 0 で埋まっている
   ft.build(p, fa, lim(p), false), bk= ft.bk;  // L は十分大きいので空きの確認はしない
   dmem.alloc(4 * (size_t)(ft.lim + 1)), dl= dmem.get();
  }
  build(g % p);
 }
 // g^x ≡ a (mod p) となる 0 ≤ x < p - 1。a ≡ 0 (mod p) なら -1
 long long operator()(unsigned long long a) const {
  if(a >= p) a%= p;
  if(small) return a ? (long long)dl[a] : -1;
  const u32 b= (u32)a, f= fa[(u32)((u128)b * bk >> 64)], den= f & 0xffff;
  const i32 num= (i32)(den * b - (f >> 16) * p);
  const u32 s= (u32)(num >> 31), an= ((u32)num ^ s) - s;
  u32 r= dl[an] + (halfp & s) + pm1 - dl[den];  // < 3 (p - 1)
  u32 t= r - pm1;
  r= t + (pm1 & (u32)((i32)t >> 31));
  t= r - pm1;
  r= t + (pm1 & (u32)((i32)t >> 31));
  return a ? (long long)r : -1;
 }
};
inline void DiscreteLogTable::build(u32 g) {
 using namespace discrete_log_table_internal;
 u32* const dl= this->dl;
 if(small) {  // g の冪を 4 本の鎖でたどる
  const u32 pm1= this->pm1;
  const log_table_internal::Mont M(p);
  const u32 g1= M.to(g), g2= M.mul(g1, g1), g3= M.mul(g2, g1), g4= M.mul(g3, g1);
  u32 x[4]= {g1, g2, g3, g4};
  for(u32 i= 1; i < pm1; i+= 4)
   for(u32 d= 0; d < 4; ++d) {
    if(i + d < pm1) dl[M.from(x[d])]= i + d;
    x[d]= M.mul(x[d], g4);
   }
  return;
 }
 log_table_internal::build_log(p, g, ft.lim, log_table_internal::Mont(p), ft, dl);
}
