#pragma once
// ベルヌーイ数 B_0, ..., B_n。x/(e^x - 1) = Σ_j B_j x^j/j! の係数で、B_0 = 1、B_1 = -1/2 の流儀。
// x/(e^x - 1) = 1 / Σ_{j>=0} x^j/(j+1)! なので、fps の逆元 1 回で作る。手間は O(M(n)) で、M は畳み込みの手間。
// 核はテンプレート引数 Conv で受け、畳み込みの共通の口 (convolve.hpp) に渡す。
// K は体で、ZMod なら法は素数。1/(n+1)! を使うので、n + 1 は法より小さいこと。
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/fps.hpp"

// 引数に K が無いので、K を先に書く (pow_table と同じ並び)。Conv を選ぶときは bernoulli_numbers<K, Conv>(n)。
template <class K, class Conv= convolve_internal::Auto> std::vector<K> bernoulli_numbers(int n) {
 assert(n >= 0);
 // f[j] = 1/(j+1)!。(n+1)! を 1 本積んでから、上から下ろして逆数を作る。
 std::vector<K> f(n + 1);
 K fact(1);
 for (int i= 2; i <= n + 1; ++i) fact*= K(i);
 K inv= fact.inv();
 for (int i= n; i >= 0; --i) f[i]= inv, inv*= K(i + 1);
 std::vector<K> b= fps::inv<Conv>(f, n + 1);
 // 逆元の j 次の係数は B_j/j! なので、j! を掛けて B_j に戻す。
 K jf(1);
 for (int j= 0; j <= n; ++j) b[j]*= jf, jf*= K(j + 1);
 return b;
}
