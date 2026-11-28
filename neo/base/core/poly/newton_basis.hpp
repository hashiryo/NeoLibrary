#pragma once
// monomial 基底から Newton 基底への変換。
//   f(X) = Σ a_i X^i = Σ b_i Π_{j<i} (X - p_j) となる b を返す。
// Newton 基底から monomial 基底への写像 T: b -> f は下三角 (Q_i = Π_{j<i}(X - p_j) の X^i の係数が 1) なので、
// その転置を降ろして T^{-1} f を作る。根の多項式 P = Π (X - p_j) の反転の逆数を 1 回だけ取り、
// 木を上から下りながら、右の子の多項式を掛けて高い側の半分を左の子へ、残りを右の子へ渡す。
// 手間は O(M(n) log n)。部分積木は昇冪で持ち、n は 2 の冪に切り上げて余りを (X - 0) で埋める
// (答えの先頭 n 個だけを読む)。
// 核はテンプレート引数 Conv で受け、畳み込みの共通の口と fps::inv に渡す。K は体で、点は何でもよい。
// 出典: Library Checker の conversion_from_monomial_basis_to_newton_basis の correct.cpp (2026-11-29 に参照)。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/fps.hpp"

// a の多項式を、点 p の Newton 基底 (Π_{j<i}(X - p_j)) の係数に直す。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> monomial_to_newton(const std::vector<K>& a, const std::vector<K>& p) {
 const int n= int(a.size());
 assert(int(p.size()) == n);
 std::vector<K> res(n, K());
 if (n == 0) return res;
 int s= 1;
 while (s < n) s<<= 1;
 // 部分積木 (昇冪)。i >= n の葉は X。
 std::vector<std::vector<K>> prod(2 * s);
 for (int i= 0; i < s; ++i) {
  prod[s + i].assign(2, K());
  prod[s + i][1]= K(1), prod[s + i][0]= -(i < n ? p[i] : K());
 }
 for (int i= s - 1; i >= 1; --i) prod[i]= convolve<Conv>(prod[2 * i], prod[2 * i + 1]);
 // 根の多項式の反転の逆数と、f の反転の積。g = rev(rev(f) / rev(P))。
 std::vector<K> f(s, K()), pr(prod[1].rbegin(), prod[1].rend());
 for (int i= 0; i < n; ++i) f[s - 1 - i]= a[i];
 const std::vector<K> iv= fps::inv<Conv>(pr, s);
 std::vector<K> g= convolve<Conv>(f, iv);
 g.resize(s), std::reverse(g.begin(), g.end());
 // 転置の降下。節 i の h[i] は部分木の大きさ t の長さで、子は t/2 ずつ。
 std::vector<std::vector<K>> h(2 * s);
 h[1]= std::move(g);
 for (int i= 1; i < s; ++i) {
  const int sz= int(prod[2 * i + 1].size()) - 1;
  const std::vector<K> q= convolve<Conv>(h[i], prod[2 * i + 1]);
  h[2 * i].assign(q.begin() + sz, q.begin() + 2 * sz);
  h[2 * i + 1].assign(h[i].begin() + sz, h[i].end());
 }
 for (int i= 0; i < n; ++i) res[i]= h[s + i][0];
 return res;
}
