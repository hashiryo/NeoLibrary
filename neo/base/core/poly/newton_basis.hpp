#pragma once
// 単項式の基底と Newton 基底の行き来。
//   monomial_to_newton: f(X) = Σ a_i X^i = Σ b_i Π_{j<i} (X - p_j) となる b を返す。
//   newton_to_monomial: その逆向きで、b から f の単項式の係数を返す。
// どちらも O(M(n) log n)。点の部分積木 (point_tree.hpp) の上で回す。
// Newton 基底から単項式の基底への写像 T: b -> f は下三角 (Q_i = Π_{j<i} (X - p_j) の X^i の係数が 1) なので、その転置を降ろして T^{-1} f を作る。
// 根で rev(f) / P* (P = Π (X - p_j)) を 1 回だけ求め、木の down で葉まで降ろす。逆向きは、区間の後半の多項式に前半の積を掛けて足す分割統治で、木の up になる。
// 核はテンプレート引数 Conv で受ける。K は体で、点は何でもよい (重なってもよい)。
// 出典: monomial_to_newton の形は Library Checker の conversion_from_monomial_basis_to_newton_basis の correct.cpp (2026-11-29 に参照)。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/fps.hpp"
#include "neo/base/core/poly/point_tree.hpp"

// a の多項式を、点 p の Newton 基底 (Π_{j<i}(X - p_j)) の係数に直す。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> monomial_to_newton(const std::vector<K>& a, const std::vector<K>& p) {
 assert(a.size() == p.size());
 if (a.empty()) return {};
 const point_tree_internal::PointTree<Conv, K> tree(p, true);
 std::vector<K> v= fps::div<Conv>(std::vector<K>(a.rbegin(), a.rend()), tree.poly(), int(a.size()));
 return tree.template down<true>(v), v;
}

// b が f = Σ b_i Π_{j<i} (X - p_j) の係数であるとき、f の単項式の係数を返す。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> newton_to_monomial(const std::vector<K>& b, const std::vector<K>& p) {
 assert(b.size() == p.size());
 if (b.empty()) return {};
 const point_tree_internal::PointTree<Conv, K> tree(p, true);
 std::vector<K> v= b;
 tree.template up<true>(v), std::reverse(v.begin(), v.end());
 return v;
}
