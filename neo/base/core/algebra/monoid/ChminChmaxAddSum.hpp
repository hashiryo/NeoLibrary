#pragma once
#include <limits>
#include <type_traits>
// 区間 chmin、区間 chmax、区間加算と、区間の和、最大、最小のモノイド monoid::ChminChmaxAddSum<V>
// (Segment Tree Beats)。V は 64 bit 以下の符号付き整数。
// 速い木は neo/base/ds/range/segtree/ChminChmaxAddSum.hpp にあり、このヘッダは読まない。
namespace monoid {
template <class V> struct ChminChmaxAddSum {
 using commute= void;
 static_assert(std::is_integral_v<V> && std::is_signed_v<V> && sizeof(V) <= 8, "V は 64 bit 以下の符号付き整数");
 struct T {
  long long sum;
  V max, min;
  T()= default;
  constexpr T(long long s, V mx, V mn): sum(s), max(mx), min(mn) {}
  // 1 要素の値。
  constexpr T(V x): sum(x), max(x), min(x) {}
  constexpr bool operator==(const T&) const= default;
 };
 struct E {
  V lb, ub, add;
 };
 static constexpr E chmin(V x) { return {std::numeric_limits<V>::lowest(), x, 0}; }
 static constexpr E chmax(V x) { return {x, std::numeric_limits<V>::max(), 0}; }
 static constexpr E add(V x) { return {std::numeric_limits<V>::lowest(), std::numeric_limits<V>::max(), x}; }
 static constexpr T ti() { return {0, std::numeric_limits<V>::lowest(), std::numeric_limits<V>::max()}; }
 static constexpr T op(const T& a, const T& b) { return {a.sum + b.sum, a.max < b.max ? b.max : a.max, b.min < a.min ? b.min : a.min}; }
};
}
