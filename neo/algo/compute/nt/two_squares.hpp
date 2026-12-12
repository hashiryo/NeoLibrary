#pragma once
#include <cassert>
#include <optional>
#include <utility>
#include "neo/algo/compute/nt/factorize.hpp"
#include "neo/algo/compute/nt/kth_root.hpp"
#include "neo/base/core/nt/gaussian_integer.hpp"
#include "neo/base/core/nt/sqrt_mod.hpp"
// n = a^2 + b^2 (0 <= a <= b) の 1 組を返す。表せなければ std::nullopt。n <= 10^18。
// n を素因数分解し、p ≡ 1 (mod 4) の素数 p ごとに Cornacchia の方法で p = x^2 + y^2 を 1 組出して、
// 2 と p ≡ 3 (mod 4) の素数べきと合わせ、ガウス整数の積にまとめる。p ≡ 3 (mod 4) が奇数乗で入る n は表せない。
namespace two_squares_internal {
using u64= unsigned long long;
using i64= long long;
using G= GaussianInteger<i64>;
// 奇素数 p ≡ 1 (mod 4) を x^2 + y^2 (0 <= x <= y) に分ける (Cornacchia)。分けられなければ {0, 0}。
inline std::pair<u64, u64> cornacchia(u64 p) {
 const long long s= sqrt_mod(p - 1, p);  // s^2 ≡ -1 (mod p)
 if(s < 0) return {0, 0};
 for(int t= 0; t < 2; ++t) {  // -1 の平方根は 2 つあり、どちらでも分けられる
  u64 a= p, b= t ? p - (u64)s : (u64)s;
  while(b > p / b) {  // b^2 > p のあいだ Euclid
   const u64 c= a % b;
   a= b, b= c;
  }
  const u64 y2= p - b * b, y= kth_root(y2, 2);
  if(y * y == y2) return b <= y ? std::pair<u64, u64>{b, y} : std::pair<u64, u64>{y, b};
 }
 return {0, 0};
}
}  // namespace two_squares_internal
// n = a^2 + b^2 (0 <= a <= b) の 1 組を返す。表せなければ std::nullopt。
inline std::optional<std::pair<unsigned long long, unsigned long long>> two_squares(unsigned long long n) {
 using namespace two_squares_internal;
 assert(n <= 1000000000000000000ull);
 if(n == 0) return std::pair<u64, u64>{0, 0};
 G acc(1, 0);
 for(auto [p, e]: factorize_pairs(n)) {
  if(p == 2) {
   for(int i= 0; i < e; ++i) acc*= G(1, 1);  // (1 + i)^e のノルムが 2^e
  } else if(p % 4 == 3) {
   if(e & 1) return std::nullopt;
   for(int i= 0; i < e / 2; ++i) acc*= G((i64)p, 0);  // p^(e/2) は実数のガウス整数
  } else {
   const auto [x, y]= cornacchia(p);
   if(x == 0 && y == 0) return std::nullopt;  // factorize が素数を返すので起きない
   const G base((i64)x, (i64)y);
   for(int i= 0; i < e; ++i) acc*= base;
  }
 }
 const i64 a= acc.a < 0 ? -acc.a : acc.a, b= acc.b < 0 ? -acc.b : acc.b;
 return a <= b ? std::pair<u64, u64>{(u64)a, (u64)b} : std::pair<u64, u64>{(u64)b, (u64)a};
}
