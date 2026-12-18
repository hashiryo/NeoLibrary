#pragma once
#include <cmath>
// 整数の平方根と立方根の核。squarefree、divisor_count_sum、sigma_sum が同じ本文を持っていたので、
// ここに 1 つ置く。公開の名前ではない。
// isqrt(n) は ⌊√n⌋、icbrt(n) は ⌊∛n⌋ で、u64 の全域 (0 ≤ n ≤ 2^64-1) で正しい値になる。
// double の sqrt と cbrt で見積もった値を、128 bit の積で前後から直す。
namespace isqrt_internal {
using u64= unsigned long long;
using u128= unsigned __int128;
[[gnu::always_inline]] inline u64 isqrt(u64 n) {
 u64 r= (u64)std::sqrt((double)n);
 while((u128)r * r > n) --r;
 while((u128)(r + 1) * (r + 1) <= n) ++r;
 return r;
}
[[gnu::always_inline]] inline u64 icbrt(u64 n) {
 u64 r= (u64)std::cbrt((double)n);
 while((u128)r * r * r > n) --r;
 while((u128)(r + 1) * (r + 1) * (r + 1) <= n) ++r;
 return r;
}
}  // namespace isqrt_internal
