#pragma once
// ラベル付きの単純無向グラフの数え上げ。頂点には 1 から n の番号が付いている (n 個の頂点は区別できる) ものとし、
// 辺は 2 頂点の組で、自己ループと多重辺は無い。
//   labeled_graph_count<T>(n): n 頂点のグラフの数 2^(n(n-1)/2)。O(log n)
//   labeled_graph_counts<T>(n): n = 0..N の列。O(N)
//   connected_labeled_graph_count<T>(n): n 頂点の連結なグラフの数。O(M(n))
//   connected_labeled_graph_counts<T>(n): n = 0..N の列。O(M(N))
//   labeled_graph_count_with_edges<T>(n, m): n 頂点で辺がちょうど m 本のグラフの数 C(n(n-1)/2, m)。O(min(m, e - m)) ほど
// 連結の数は、指数型母関数 G(x) = Σ 2^(i(i-1)/2) x^i / i! の log (C = log G) から、c_i = i! [x^i] C で出す。
// T は ZMod<P> などの体で、P は素数。連結の数を求める fps::log は核を Conv で受けるので、使う側で核
// (neo/base/core/convolve/ntt.hpp など) を include する。998244353 のような 2^20 | P - 1 の素数なら NTT で
// O(N log N) になり、N = 10^6 でも動く。N は法 P より小さいこと (i! の逆元を作るため)。
// 辺の数と連結を両方決めた数は、2 変数の母関数の log が要るので、ここには置いていない。
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/fps.hpp"

namespace labeled_graph_count_internal {
using u64= unsigned long long;
inline u64 pow_mod(u64 a, u64 e, u64 p) {
 u64 r= 1;
 for(; e; e>>= 1, a= a * a % p)
  if(e & 1) r= r * a % p;
 return r;
}
// C(a, b) mod p。p は素数で、a, b は 0 以上。Lucas の定理で p 進の桁ごとに C(a_i, b_i) を出して掛ける。
// 桁の C は min(b_i, a_i - b_i) 回の掛け算で求める。途中の積は p^2 未満なので u64 に収まる。
inline u64 binom_mod(u64 a, u64 b, u64 p) {
 u64 r= 1;
 while(a || b) {
  const u64 ai= a % p, bi= b % p;
  if(bi > ai) return 0;
  const u64 k= std::min(bi, ai - bi);
  u64 num= 1, den= 1;
  for(u64 i= 0; i < k; ++i) num= num * (ai - i) % p, den= den * (i + 1) % p;
  r= r * num % p * pow_mod(den, p - 2, p) % p;
  a/= p, b/= p;
 }
 return r;
}
}  // namespace labeled_graph_count_internal

// n 頂点のグラフの数 2^(n(n-1)/2)。
template <class T> T labeled_graph_count(int n) {
 assert(n >= 0);
 const unsigned long long e= (unsigned long long)n * (unsigned long long)(n - 1) / 2;
 return T(2).pow(e);
}

// n = 0..N の列。g[i] = 2^(i(i-1)/2) を、2 の冪を掛けながら作る。g[0] = 1 は空のグラフ (辺が無いグラフ 1 つ)。
template <class T> std::vector<T> labeled_graph_counts(int n) {
 assert(n >= 0);
 std::vector<T> g(std::size_t(n) + 1, T(1));
 T p2= T(1);  // 2^(i-1)
 for(int i= 1; i <= n; ++i) g[i]= g[i - 1] * p2, p2*= T(2);
 return g;
}

// n = 0..N の連結なグラフの数。c[0] = 0 (空のグラフは連結でない)、c[1] = 1。
template <class T, class Conv= convolve_internal::Auto> std::vector<T> connected_labeled_graph_counts(int n) {
 assert(n >= 0);
 const int len= n + 1;
 std::vector<T> fact(len, T(1)), ifact(len, T(1)), f(len);
 for(int i= 1; i < len; ++i) fact[i]= fact[i - 1] * T(i);
 ifact[n]= fact[n].inv();
 for(int i= n; i >= 1; --i) ifact[i - 1]= ifact[i] * T(i);
 const std::vector<T> g= labeled_graph_counts<T>(n);
 for(int i= 0; i < len; ++i) f[i]= g[i] * ifact[i];
 f= fps::log<Conv>(f, len);
 for(int i= 0; i < len; ++i) f[i]*= fact[i];
 return f;
}

// n 頂点の連結なグラフの数。c[0] = 0。
template <class T, class Conv= convolve_internal::Auto> T connected_labeled_graph_count(int n) {
 return connected_labeled_graph_counts<T, Conv>(n)[n];
}

// n 頂点で辺がちょうど m 本のグラフの数 C(n(n-1)/2, m)。m < 0 か m > n(n-1)/2 なら 0。
// T は ZMod<P> で、P は素数。Lucas の定理で桁ごとに求めるので、n が P より大きくてもよい。
// 時間は p 進の桁ごとの min(m_i, e_i - m_i) の和に比例する (m が小さいか、e - m が小さいときに速い)。
template <class T> T labeled_graph_count_with_edges(int n, long long m) {
 assert(n >= 0);
 const unsigned long long e= (unsigned long long)n * (unsigned long long)(n - 1) / 2;
 if(m < 0 || (unsigned long long)m > e) return T();
 return T(labeled_graph_count_internal::binom_mod(e, (unsigned long long)m, T::mod()));
}
