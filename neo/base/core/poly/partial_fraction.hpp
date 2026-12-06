#pragma once
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/multipoint.hpp"
#include "neo/base/core/poly/poly_product.hpp"
// 部分分数分解 (分母が相異なる 1 次式 1 - a_i x の積のとき)。
// f(x) / Π_i (1 - a_i x) = Σ_i c_i / (1 - a_i x) を満たす c を返す。deg f < n、a_i は相異なり 0 でないこと。
//
// 両辺に Π(1 - a_i x) を掛けて x = 1 / a_i を代入すると、c_i = a_i^{n-1} f(1 / a_i) / Π_{j≠i} (a_i - a_j) になる。
// f を反転した多項式 fr (fr[i] = f[n-1-i]) を使うと a_i^{n-1} f(1/a_i) = fr(a_i) で、Π_{j≠i}(a_i - a_j) は
// g = Π(x - a_i) の微分 g' の a_i での値。どちらも多点評価で O(M(n) log n) で求まる。
// 手間は部分積木と多点評価で O(M(n) log n) (NTT なら O(n log^2 n))。

// f(x) / Π_i (1 - a_i x) = Σ_i c_i / (1 - a_i x) の c (長さ n) を返す。
// deg f < n (f の長さは n 以下)、a_i は相異なり 0 でないこと。K は体で、ZMod なら法は素数。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> partial_fraction(const std::vector<K>& f, const std::vector<K>& a) {
 const int n= int(a.size());
 assert(int(f.size()) <= n);
 std::vector<K> res(n);
 if(n == 0) return res;
 // fr は f の反転 (長さ n に 0 詰め)
 std::vector<K> fr(n);
 for(int i= 0; i < int(f.size()); ++i) fr[n - 1 - i]= f[i];
 // g = Π (x - a_i) と、その微分 g'
 std::vector<std::vector<K>> lin(n);
 for(int i= 0; i < n; ++i) {
  assert(a[i] != K());
  lin[i]= {-a[i], K(1)};
 }
 const std::vector<K> g= poly_product<Conv>(std::move(lin));
 std::vector<K> dg(g.size() - 1);
 for(int i= 1; i < int(g.size()); ++i) dg[i - 1]= g[i] * K(i);
 const std::vector<K> v= multipoint_eval<Conv>(fr, a);
 const std::vector<K> d= multipoint_eval<Conv>(dg, a);
 for(int i= 0; i < n; ++i) res[i]= v[i] / d[i];
 return res;
}
