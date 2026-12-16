#pragma once
#include <cassert>
#include <cstddef>
#include "neo/base/core/linalg/Matrix.hpp"
#include "neo/base/core/linalg/closure.hpp"
// 正方行列 A の閉包 A* = I ⊕ A ⊕ A² ⊕ … の、Matrix を受ける包み。条件 2 (どの閉路でも 1 ⊕ c = 1) の半環で使い、
// A を写して閉じた行列を返す。中では closure.hpp の closure を呼ぶ。
template <class X> Matrix<X> closure(const Matrix<X>& a) {
 assert(a.h == a.w);
 Matrix<X> r= a;
 closure<structure_of<X>>(a.h, r.a.data(), std::size_t(a.w));
 return r;
}
// 条件 3 の閉包。M::star を持つ半環 (MinPlus、MaxPlus) で使い、閉路を回ると 1 より良くなる対に印を付ける。
template <class X>
requires requires(typename structure_of<X>::T c) { structure_of<X>::star(c); }
Matrix<X> closure_with_cycle(const Matrix<X>& a) {
 assert(a.h == a.w);
 Matrix<X> r= a;
 closure_with_cycle<structure_of<X>>(a.h, r.a.data(), std::size_t(a.w));
 return r;
}
