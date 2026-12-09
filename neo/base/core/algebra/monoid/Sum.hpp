#pragma once
// 和のモノイド monoid::Sum<T>。可換 (commute)。
// 速い木は neo/base/ds/range/segtree/Sum.hpp にあり、このヘッダは読まない。
namespace monoid {
template <class V> struct Sum {
 using T= V;
 using commute= void;
 static constexpr T ti() { return T(); }
 static constexpr T op(T a, T b) { return a + b; }
};
}
