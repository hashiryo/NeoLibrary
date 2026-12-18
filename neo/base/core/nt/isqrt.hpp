#pragma once
#include <cmath>
#include <type_traits>
// 整数の平方根と立方根の核。isqrt と icbrt の写しを 1 つに寄せた。公開の名前ではない。
// isqrt(n) は ⌊√n⌋、icbrt(n) は ⌊∛n⌋ で、u64 の全域 (0 ≤ n ≤ 2^64-1) で正しい値になる。
// 実行時は double の sqrt と cbrt で見積もった値を、128 bit の積で前後から直す。
// 定数評価では Newton 法で求める。
namespace isqrt_internal {
using u64= unsigned long long;
using u128= unsigned __int128;
[[gnu::always_inline]] inline constexpr u64 isqrt(u64 n) {
 if(std::is_constant_evaluated()) {
  if(n < 2) return n;
  u64 r= 1ull << ((64 - __builtin_clzll(n)) / 2 + 1);
  for(u64 s; (s= (r + n / r) / 2) < r;) r= s;
  return r;
 }
 u64 r= (u64)std::sqrt((double)n);
 while((u128)r * r > n) --r;
 while((u128)(r + 1) * (r + 1) <= n) ++r;
 return r;
}
[[gnu::always_inline]] inline constexpr u64 icbrt(u64 n) {
 if(std::is_constant_evaluated()) {
  if(n < 2) return n;
  u64 r= 1ull << ((64 - __builtin_clzll(n) + 2) / 3);
  for(u64 s; (s= (2 * r + n / (r * r)) / 3) < r;) r= s;
  return r;
 }
 u64 r= (u64)std::cbrt((double)n);
 while((u128)r * r * r > n) --r;
 while((u128)(r + 1) * (r + 1) * (r + 1) <= n) ++r;
 return r;
}
}  // namespace isqrt_internal
