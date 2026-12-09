#pragma once
#include <array>
// 区間の 1 次関数と区間和のモノイド monoid::AffineSum<Z> (遅延) と、区間の 1 次関数と 1 点取得の
// monoid::Affine<Z> (双対)。作用 {b, c} は x -> b x + c。
// 速い木は neo/base/ds/range/segtree/Affine.hpp にあり、このヘッダは読まない。
namespace monoid {
template <class Z> struct AffineSum {
 using T= Z;
 using commute= void;
 using E= std::array<Z, 2>;
 static constexpr T ti() { return T(); }
 static constexpr T op(T a, T b) { return a + b; }
 static constexpr void mp(T& v, const E& f, int len) { v= f[0] * v + f[1] * T(len); }
 static constexpr void cp(E& pre, const E& suf) { pre= {suf[0] * pre[0], suf[0] * pre[1] + suf[1]}; }
};
template <class Z> struct Affine {
 using T= Z;
 using E= std::array<Z, 2>;
 static constexpr void mp(T& v, const E& f) { v= f[0] * v + f[1]; }
 static constexpr void cp(E& pre, const E& suf) { pre= {suf[0] * pre[0], suf[0] * pre[1] + suf[1]}; }
};
}
