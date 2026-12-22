#pragma once
// 多点評価と補間。どちらも点の部分積木 (point_tree.hpp) の上で、転置の形で計算する。
// 多点評価は、根の多項式 P = Π (X - x_i) で割った余り S を作り、rev(S) / P* を木の down で葉まで降ろす。割り算は根の 1 回だけで、あとは範囲の積だけ。
// 補間は、P' を同じ木で評価して w_i = y_i / P'(x_i) を作り、木の up で Σ_i w_i P / (X - x_i) にまとめる。
// 核はテンプレート引数 Conv で受ける。K は体で、補間の点は相異なること。
// 小さい n では lagrange::interpolate (O(n^2)) の方が速いことがある。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/elementwise.hpp"
#include "neo/base/core/poly/fps.hpp"
#include "neo/base/core/poly/point_tree.hpp"
#include "neo/base/core/poly/poly_divmod_fast.hpp"

namespace multipoint_internal {
// tree の点での f の値。p は tree.poly()。
template <class Conv, class K> std::vector<K> eval(const point_tree_internal::PointTree<Conv, K>& tree, const std::vector<K>& p, std::vector<K> f) {
 const int n= int(p.size()) - 1;
 if (int(f.size()) > n) f= poly_divmod_fast<Conv>(f, std::vector<K>(p.rbegin(), p.rend())).second;
 f.resize(n), std::reverse(f.begin(), f.end());
 f= fps::div<Conv>(f, p, n);
 return tree.template down<false>(f), f;
}
// a[i] / P'(x_i)。P' の i 次の係数は、P の i + 1 次の係数 p[n - 1 - i] の i + 1 倍。
template <class Conv, class K> std::vector<K> divide_by_derivative(const point_tree_internal::PointTree<Conv, K>& tree, const std::vector<K>& p, std::vector<K> a) {
 constexpr bool SIMD= fps::fps_internal::lanes<Conv, K>;
 const int n= int(p.size()) - 1;
 std::vector<K> f(p.rend() - n, p.rend());
 mul_index<SIMD>(f.data(), f.data(), n, 1), f= eval<Conv>(tree, p, std::move(f));
 return div_each<SIMD>(a.data(), f.data(), n), a;
}
}  // namespace multipoint_internal

// f の x[0..m) での値。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> multipoint_eval(const std::vector<K>& f, const std::vector<K>& x) {
 if (x.empty() || f.size() < 2) return std::vector<K>(x.size(), f.empty() ? K() : f[0]);
 const point_tree_internal::PointTree<Conv, K> tree(x);
 return multipoint_internal::eval<Conv>(tree, tree.poly(), f);
}

// 点 (x_i, y_i) (i < n) を通る n - 1 次以下の多項式の係数。点は相異なること。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> interpolate(const std::vector<K>& x, const std::vector<K>& y) {
 assert(x.size() == y.size());
 if (x.empty()) return {};
 const point_tree_internal::PointTree<Conv, K> tree(x);
 std::vector<K> f= multipoint_internal::divide_by_derivative<Conv>(tree, tree.poly(), y);
 tree.template up<false>(f), std::reverse(f.begin(), f.end());
 return f;
}
