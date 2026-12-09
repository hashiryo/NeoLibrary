#pragma once
#include <limits>
// 区間代入の作用を持つモノイド monoid::AssignSum<T>、monoid::AssignMin<T>、monoid::AssignMax<T>。
// 作用は値の代入で、可換 (commute)。最小と最大は冪等 (idempotent) でもある。
// 速い木は neo/base/ds/range/segtree/assign.hpp にあり、このヘッダは読まない。
namespace monoid {
template <class V> struct AssignSum {
 using T= V;
 using commute= void;
 using E= V;
 static constexpr T ti() { return T(); }
 static constexpr T op(T a, T b) { return a + b; }
 static constexpr void mp(T& v, E x, int len) { v= x * T(len); }
 static constexpr void cp(E& pre, E suf) { pre= suf; }
};
template <class V> struct AssignMin {
 using T= V;
 using commute= void;
 using idempotent= void;
 using E= V;
 static constexpr T ti() { return std::numeric_limits<V>::max(); }
 static constexpr T op(T a, T b) { return b < a ? b : a; }
 static constexpr void mp(T& v, E x) { v= x; }
 static constexpr void cp(E& pre, E suf) { pre= suf; }
};
template <class V> struct AssignMax {
 using T= V;
 using commute= void;
 using idempotent= void;
 using E= V;
 static constexpr T ti() { return std::numeric_limits<V>::lowest(); }
 static constexpr T op(T a, T b) { return a < b ? b : a; }
 static constexpr void mp(T& v, E x) { v= x; }
 static constexpr void cp(E& pre, E suf) { pre= suf; }
};
}
