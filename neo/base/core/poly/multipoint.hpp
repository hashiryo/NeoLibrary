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
// tree の点での P' の値。rev(P') の j 次の係数は (n - j) p[j]。
template <class Conv, class K> std::vector<K> eval_derivative(const point_tree_internal::PointTree<Conv, K>& tree, const std::vector<K>& p) {
 const int n= int(p.size()) - 1;
 std::vector<K> f(n);
 for (int j= 0; j < n; ++j) f[n - 1 - j]= p[j] * K(n - j);
 return eval<Conv>(tree, p, std::move(f));
}
// a[i] / b[i]。逆元は、全部の積の逆元 1 つから順に戻す。
template <class K> std::vector<K> divide(std::vector<K> a, const std::vector<K>& b) {
 const int n= int(a.size());
 std::vector<K> pre(n + 1, K(1));
 for (int i= 0; i < n; ++i) pre[i + 1]= pre[i] * b[i];
 K inv= K(1) / pre[n];
 for (int i= n; i--; inv*= b[i]) a[i]*= inv * pre[i];
 return a;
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
 std::vector<K> f= multipoint_internal::divide(y, multipoint_internal::eval_derivative<Conv>(tree, tree.poly()));
 tree.template up<false>(f), std::reverse(f.begin(), f.end());
 return f;
}
