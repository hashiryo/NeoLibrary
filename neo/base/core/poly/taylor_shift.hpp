#pragma once
// 多項式のテイラーシフト f(x + c)。f の全体 (次数 + 1 項) を返す。
// f(x+c) = Σ_j x^j/j! · Σ_{i>=j} a_i i! c^{i-j}/(i-j)! で、後ろの和は 1 回の畳み込み。
// 核はテンプレート引数 Conv で受け、畳み込みの共通の口 (convolve.hpp) の convolve に渡す。
// K は体で、|f| は法 (標数) より小さいこと (1/j! を使う)。
#include <array>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"

namespace taylor_shift_internal {
// [0, n) を 4 つの区間に分け、区間ごとの部分積と逆元の漸化式を 4 本同時に回す (1 本だと掛け算が前の掛け算の結果を待つ)。
// b[k] = c^k / k! も同じ分け方で作る。n >= 1 で、n は標数より小さいこと。
template <class K> void tables(int n, K c, std::vector<K>& fact, std::vector<K>& ifact, std::vector<K>& b) {
 const int L= n / 4;
 const std::array<int, 5> s= {0, L, 2 * L, 3 * L, n};
 std::array<K, 4> acc= {K(1), K(1), K(1), K(1)};
 for (int t= 0; t < L; ++t)
  for (int j= 0; j < 4; ++j) {
   const int i= s[j] + t;
   if (i) acc[j]*= K(i);
   fact[i]= acc[j];
  }
 for (int i= 4 * L; i < n; ++i) {
  if (i) acc[3]*= K(i);
  fact[i]= acc[3];
 }
 K pre= K(1);
 for (int j= 1; j < 4; ++j) {
  pre*= acc[j - 1];
  for (int i= s[j]; i < s[j + 1]; ++i) fact[i]*= pre;
 }
 // cur[j] は区間 j の次に書く逆階乗。区間の上端の値は、それより上の区間の積を掛けて作る。
 std::array<K, 4> cur;
 cur[3]= fact[n - 1].inv();
 for (int j= 3; j > 0; --j) cur[j - 1]= cur[j] * acc[j];
 for (int i= n - 1; i >= 4 * L; --i) ifact[i]= cur[3], cur[3]*= K(i);
 for (int t= L - 1; t >= 0; --t)
  for (int j= 0; j < 4; ++j) {
   const int i= s[j] + t;
   ifact[i]= cur[j], cur[j]*= K(i);
  }
 K cl= K(1), x= c;  // c^L
 for (int e= L; e; e>>= 1, x*= x)
  if (e & 1) cl*= x;
 std::array<K, 4> cp= {K(1), cl, cl * cl, cl * cl * cl};
 for (int t= 0; t < L; ++t)
  for (int j= 0; j < 4; ++j) {
   const int i= s[j] + t;
   b[i]= cp[j] * ifact[i], cp[j]*= c;
  }
 for (int i= 4 * L; i < n; ++i) b[i]= cp[3] * ifact[i], cp[3]*= c;
}
}  // namespace taylor_shift_internal

template <class Conv= convolve_internal::Auto, class K>
std::vector<K> taylor_shift(const std::vector<K>& f, K c) {
 const int n= int(f.size());
 if (n == 0 || c == K()) return f;
 std::vector<K> fact(n), ifact(n), a(n), b(n);
 taylor_shift_internal::tables(n, c, fact, ifact, b);
 // A[i] = a_{n-1-i} (n-1-i)!、B[k] = c^k / k!。(A * B)[n-1-j] = Σ_{i>=j} a_i i! c^{i-j}/(i-j)!。
 for (int i= 0; i < n; ++i) a[i]= f[n - 1 - i] * fact[n - 1 - i];
 const std::vector<K> t= convolve<Conv>(a, b);
 std::vector<K> g(n);
 for (int j= 0; j < n; ++j) g[j]= t[n - 1 - j] * ifact[j];
 return g;
}
