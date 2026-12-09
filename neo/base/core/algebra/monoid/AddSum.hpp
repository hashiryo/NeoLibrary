#pragma once
// 区間加算と区間和のモノイド monoid::AddSum<T>。作用は加算で、可換 (commute)。
// 速い木は neo/base/ds/range/segtree/AddSum.hpp にあり、このヘッダは読まない。
namespace monoid {
template <class V> struct AddSum {
 using T= V;
 using commute= void;
 using E= V;
 static constexpr T ti() { return T(); }
 static constexpr T op(T a, T b) { return a + b; }
 static constexpr void mp(T& v, E x, int len) { v+= x * T(len); }
 static constexpr void cp(E& pre, E suf) { pre+= suf; }
};
}
