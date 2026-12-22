#pragma once
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/multipoint.hpp"
#include "neo/base/core/poly/point_tree.hpp"
// 部分分数分解 (分母が相異なる 1 次式 1 - a_i x の積のとき)。
// f(x) / Π_i (1 - a_i x) = Σ_i c_i / (1 - a_i x) を満たす c を返す。deg f < n、a_i は相異なり 0 でないこと。
//
// 両辺に Π(1 - a_i x) を掛けて x = 1 / a_i を代入すると、c_i = a_i^{n-1} f(1 / a_i) / Π_{j≠i} (a_i - a_j) になる。
// f を反転した多項式 fr (fr[i] = f[n-1-i]) を使うと a_i^{n-1} f(1/a_i) = fr(a_i) で、Π_{j≠i}(a_i - a_j) は g = Π(x - a_i) の微分 g' の a_i での値。
// どちらも、同じ点の部分積木 (point_tree.hpp) の上の多点評価で求める。手間は O(M(n) log n) (NTT なら O(n log^2 n))。

// f(x) / Π_i (1 - a_i x) = Σ_i c_i / (1 - a_i x) の c (長さ n) を返す。
// deg f < n (f の長さは n 以下)、a_i は相異なり 0 でないこと。K は体で、ZMod なら法は素数。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> partial_fraction(const std::vector<K>& f, const std::vector<K>& a) {
 const int n= int(a.size());
 assert(int(f.size()) <= n);
 if(n == 0) return {};
 for([[maybe_unused]] const K& x: a) assert(x != K());
 std::vector<K> fr(n);
 std::copy(f.begin(), f.end(), fr.rbegin());
 const point_tree_internal::PointTree<Conv, K> tree(a);
 const std::vector<K> p= tree.poly();
 return multipoint_internal::divide(multipoint_internal::eval<Conv>(tree, p, fr), multipoint_internal::eval_derivative<Conv>(tree, p));
}
