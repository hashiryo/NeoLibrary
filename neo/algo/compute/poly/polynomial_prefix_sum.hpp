#pragma once
// 多項式 f の前からの和 g(x) = Σ_{i=0}^{x-1} f(i) (g(0) = 0、g は f より次数が 1 つ上) の係数。
// ベルヌーイ数 B_j (x/(e^x - 1) = Σ_j B_j x^j/j!) を使う。Σ_{i<x} i^j = j! Σ_{b=0}^{j} B_b/b! · x^{j+1-b}/(j+1-b)! なので、
// g の k 次の係数は g_k = Σ_{j>=k-1} f_j j! B_{j+1-k}/(j+1-k)! (k >= 1) になる。
// a_j = f_j j! と、B_j/j! を逆順に並べた b_j の積を取れば、g_k = (a * b)_{d-1+k}/k! (d = deg f)。
// 手間は O(M(d + 1)): ベルヌーイ数 (fps の逆元 1 回) と畳み込み 1 回。
// 核はテンプレート引数 Conv で受け、畳み込みの共通の口 (convolve.hpp) に渡す。
// K は体で、ZMod なら法は素数。1/(d+1)! を使うので、d + 1 は法より小さいこと。
#include <vector>
#include "neo/algo/count/nt/bernoulli.hpp"
#include "neo/base/core/convolve/convolve.hpp"

template <class Conv= convolve_internal::Auto, class K> std::vector<K> polynomial_prefix_sum(const std::vector<K>& f) {
 const int d= int(f.size()) - 1;
 if (d < 0) return {};
 // 階乗とその逆数 (0 から d + 1 まで)。
 std::vector<K> fact(d + 2), ifact(d + 2);
 fact[0]= K(1);
 for (int i= 1; i <= d + 1; ++i) fact[i]= fact[i - 1] * K(i);
 ifact[d + 1]= fact[d + 1].inv();
 for (int i= d + 1; i > 0; --i) ifact[i - 1]= ifact[i] * K(i);
 const std::vector<K> bern= bernoulli_numbers<K, Conv>(d);
 std::vector<K> a(d + 1), b(d + 1);
 for (int j= 0; j <= d; ++j) a[j]= f[j] * fact[j], b[d - j]= bern[j] * ifact[j];
 // 積の d 次から 2d 次までが g_k (1 <= k <= d + 1) に要る。
 std::vector<K> c(d + 1);
 convolve_range<Conv>(a.data(), d + 1, b.data(), d + 1, d, 2 * d + 1, c.data());
 std::vector<K> g(d + 2, K());  // g[0] = 0
 for (int k= 1; k <= d + 1; ++k) g[k]= c[k - 1] * ifact[k];
 return g;
}
