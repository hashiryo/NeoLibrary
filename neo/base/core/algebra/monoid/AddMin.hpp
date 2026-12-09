#pragma once
#include <limits>
// 区間加算と区間最小のモノイド monoid::AddMin<T> と、区間加算と区間最大のモノイド monoid::AddMax<T>。
// 作用は加算で、可換 (commute)。
// 速い木は neo/base/ds/range/segtree/AddMin.hpp にあり、このヘッダは読まない。
namespace monoid {
template <class V> struct AddMin {
 using T= V;
 using commute= void;
 using E= V;
 static constexpr T ti() { return std::numeric_limits<V>::max(); }
 static constexpr T op(T a, T b) { return b < a ? b : a; }
 static constexpr void mp(T& v, E x) { v+= x; }
 static constexpr void cp(E& pre, E suf) { pre+= suf; }
};
template <class V> struct AddMax {
 using T= V;
 using commute= void;
 using E= V;
 static constexpr T ti() { return std::numeric_limits<V>::lowest(); }
 static constexpr T op(T a, T b) { return a < b ? b : a; }
 static constexpr void mp(T& v, E x) { v+= x; }
 static constexpr void cp(E& pre, E suf) { pre+= suf; }
};
}
