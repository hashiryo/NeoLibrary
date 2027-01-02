#pragma once
#include <numeric>
// 最大公約数のモノイド monoid::Gcd<T>。T は整数型で、値は 0 以上を使う。単位元は 0。
// 可換 (commute) で冪等 (idempotent)。
namespace monoid {
template <class V> struct Gcd {
 using T= V;
 using commute= void;
 using idempotent= void;
 static constexpr T ti() { return 0; }
 static constexpr T op(T a, T b) { return std::gcd(a, b); }
};
}  // namespace monoid
