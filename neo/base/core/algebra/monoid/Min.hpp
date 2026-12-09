#pragma once
#include <limits>
// 最小のモノイド monoid::Min<T> と最大のモノイド monoid::Max<T>。どちらも可換 (commute) で冪等 (idempotent)。
// 速い木は neo/base/ds/range/segtree/Min.hpp にあり、このヘッダは読まない。
namespace monoid {
template <class V> struct Min {
 using T= V;
 using commute= void;
 using idempotent= void;
 static constexpr T ti() { return std::numeric_limits<V>::max(); }
 static constexpr T op(T a, T b) { return b < a ? b : a; }
};
template <class V> struct Max {
 using T= V;
 using commute= void;
 using idempotent= void;
 static constexpr T ti() { return std::numeric_limits<V>::lowest(); }
 static constexpr T op(T a, T b) { return a < b ? b : a; }
};
}
