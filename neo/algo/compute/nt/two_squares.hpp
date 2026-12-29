#pragma once
#include <cassert>
#include <optional>
#include <utility>
#include <vector>
#include "neo/algo/compute/nt/factorize.hpp"
#include "neo/algo/compute/nt/kth_root.hpp"
#include "neo/base/core/nt/gaussian_integer.hpp"
#include "neo/base/core/nt/sqrt_mod.hpp"
// n = a^2 + b^2 (0 <= a <= b) の 1 組 (two_squares) や全部の組 (two_squares_all) を返す。n <= 10^18。
// n を素因数分解し、p ≡ 1 (mod 4) の素数 p ごとに Cornacchia の方法で p = x^2 + y^2 を 1 組出して、
// 2 と p ≡ 3 (mod 4) の素数べきと合わせ、ガウス整数の積にまとめる。p ≡ 3 (mod 4) が奇数乗で入る n は表せない。
// two_squares_all は p ≡ 1 (mod 4) の素数べき p^e ごとに pi^k conj(pi)^(e-k) (k = 0..e) を掛けた積を全部作る。単位 ±1、±i を掛けて
// 実部 > 0、虚部 >= 0 に寄せた積と組は 1 対 1 なので、a <= b の組だけを残せば、並べ替えや重複の除去は要らない。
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
 using two_squares_internal::i64, two_squares_internal::u64, two_squares_internal::G;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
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
// n = a^2 + b^2 (0 <= a <= b) の組を、1 回ずつ全部返す。順は決めていない。
inline std::vector<std::pair<unsigned long long, unsigned long long>> two_squares_all(unsigned long long n) {
 using namespace two_squares_internal;
 using two_squares_internal::i64, two_squares_internal::u64, two_squares_internal::G;
 assert(n <= 1000000000000000000ull);
 std::vector<std::pair<u64, u64>> ret;
 if(n == 0) {
  ret.emplace_back(0, 0);
  return ret;
 }
 G unit_part(1, 0);  // 2 と p ≡ 3 (mod 4) の素数べきの分
 std::vector<std::pair<u64, int>> split;  // p ≡ 1 (mod 4) の素数べき
 std::size_t count= 1;
 for(auto [p, e]: factorize_pairs(n)) {
  if(p == 2) {
   for(int i= 0; i < e; ++i) unit_part*= G(1, 1);
  } else if(p % 4 == 3) {
   if(e & 1) return ret;
   for(int i= 0; i < e / 2; ++i) unit_part*= G((i64)p, 0);
  } else {
   split.emplace_back(p, e);
   count*= (std::size_t)e + 1;
  }
 }
 std::vector<G> z;
 z.reserve(count);
 z.push_back(unit_part);
 for(auto [p, e]: split) {
  const auto [x, y]= cornacchia(p);
  G pw[64];  // pi^k (e <= 25)
  pw[0]= G(1, 0);
  for(int k= 1; k <= e; ++k) pw[k]= pw[k - 1] * G((i64)x, (i64)y);
  const std::size_t m= z.size();
  z.resize(m * ((std::size_t)e + 1));
  for(int k= e; k >= 0; --k) {  // k = 0 の分が z[0, m) を上書きするので、後ろから作る
   const G f= pw[k] * G(pw[e - k].a, -pw[e - k].b);
   for(std::size_t j= 0; j < m; ++j) z[m * k + j]= z[j] * f;
  }
 }
 ret.reserve((count + 1) / 2);
 for(const G& w: z) {
  // 単位を掛けて実部 > 0、虚部 >= 0 に寄せると、実部と虚部の絶対値が入れ替わるのは符号の違うとき (と実部 0 のとき)
  const bool sw= (w.a <= 0 && w.b > 0) || (w.a >= 0 && w.b < 0);
  u64 a= (u64)(w.a < 0 ? -w.a : w.a), b= (u64)(w.b < 0 ? -w.b : w.b);
  if(sw) std::swap(a, b);
  if(a <= b) ret.emplace_back(a, b);
  else if(b == 0) ret.emplace_back(0, a);  // n が平方数のときの (0, √n)
 }
 return ret;
}
