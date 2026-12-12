#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <vector>
#include "neo/base/core/nt/enumerate_primes.hpp"
// lo ≤ p ≤ hi の素数を、区間篩 (区画ごとに √hi 以下の素数の倍数を消す) で列挙する。
// 基底の素数は enumerate_primes (30 の車輪の篩) から取る。幅は 65536 ずつの区画に分けるので、
// 篩の作業領域は幅によらず 64 KB と基底の素数列で済む。値は 64 bit で返す (hi ≤ 10^12)。
//
// k 番目の素数を返す kth_primes は、30 の車輪の篩をそのまま使うので enumerate_primes.hpp にある。
inline std::vector<unsigned long long> enumerate_primes_between(unsigned long long lo, unsigned long long hi) {
 if(lo < 2) lo= 2;
 if(lo > hi) return {};
 unsigned long long sq= (unsigned long long)std::sqrt((long double)hi);
 while(sq > 0 && sq > hi / sq) --sq;
 while((sq + 1) <= hi / (sq + 1)) ++sq;
 const std::vector<unsigned> base= enumerate_primes((unsigned)sq);
 std::vector<unsigned long long> res;
 const double w= (double)(hi - lo + 1), lh= std::log((double)(hi < 3 ? 3 : hi));
 res.reserve((std::size_t)(w / (lh > 2 ? lh - 1 : 1) + 8));
 constexpr unsigned long long BLOCK= 1ull << 16;
 std::vector<unsigned char> mark((std::size_t)std::min<unsigned long long>(BLOCK, hi - lo + 1));
 for(unsigned long long low= lo;;) {
  const unsigned long long high= std::min<unsigned long long>(hi, low + BLOCK - 1);
  const std::size_t len= (std::size_t)(high - low + 1);
  std::memset(mark.data(), 0, len);
  for(unsigned p: base) {
   const unsigned long long p2= (unsigned long long)p * p;
   if(p2 > high) break;
   unsigned long long x= p2;
   if(x < low) x= (low + p - 1) / p * p;
   for(; x <= high; x+= p) mark[(std::size_t)(x - low)]= 1;
  }
  for(unsigned long long x= low; x <= high; ++x)
   if(!mark[(std::size_t)(x - low)]) res.push_back(x);
  if(high == hi) break;
  low= high + 1;
 }
 return res;
}
