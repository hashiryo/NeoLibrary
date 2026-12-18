#pragma once
#include <array>
// 1 次関数の合成のモノイド monoid::Composite<Z>。値 {a, b} は x -> a x + b で、op(f, g) は f を先に、
// g をあとに当てた関数。eval(f, x) は f(x) で、eval(op(f, g), x) = eval(g, eval(f, x)) が成り立つ。
// SegmentTree と PathProduct の prod_eval はこの関係を使って、区間や道の関数を合成せずに x へ当てる。
// 速い木は持たず、SegmentTree は二分木の汎用の形で受ける
// (neo/base/ds/range/segtree/Composite.hpp はこのヘッダを読むだけ)。
namespace monoid {
template <class Z> struct Composite {
 using T= std::array<Z, 2>;
 static constexpr T ti() { return {Z(1), Z(0)}; }
 static constexpr T op(const T& f, const T& g) { return {g[0] * f[0], g[0] * f[1] + g[1]}; }
 // f(x)
 static constexpr Z eval(const T& f, const Z& x) { return f[0] * x + f[1]; }
};
}
