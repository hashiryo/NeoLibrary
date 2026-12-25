#pragma once
#include <optional>
#include <vector>
#include "neo/algo/compute/linalg/solve.hpp"
// 数列の初めの項 a から、多項式係数の線形漸化式 Σ_{i=0}^{d} p_i(n) a_{n+i} = 0 (n >= 0、deg p_i <= e) を当てはめる。
// 未知数は p_i の n^j の係数の (d+1)(e+1) 個で、n = 0, ..., |a| - d - 1 の式を立てて核を求める (ガウスの消去法、O(|a| K^2)、K は未知数の数)。
// 核の基底のうち p_d が 0 でない最初のものを返し、どの基底でも p_d が 0 なら std::nullopt (そのときは、どの解でも p_d は 0)。
// 返す p は p_recursive::nth (p_recursive.hpp) にそのまま渡せる形 (p[i][j] が p_i の n^j の係数)。
// 式の数が未知数より少ないと、たまたま成り立つ解を返すことがある。目安は |a| >= d + (d+1)(e+1) + 数個。当てはめた式が a の外でも
// 成り立つかと、p_d(n) が使う範囲で 0 にならないかは、使う側で確かめる。K は体 (ZMod など)。
// sirkit-cpp-library (CC0) の fit_polynomial_recurrence と同じ働きを、NeoLibrary の kernel (linalg/solve.hpp) で書いたもの。
namespace p_recursive {
template <class K> std::optional<std::vector<std::vector<K>>> guess(const std::vector<K>& a, int d, int e) {
 const int w= (d + 1) * (e + 1), rows= int(a.size()) - d;
 if(d < 1 || e < 0 || rows <= 0) return std::nullopt;
 Matrix<K> A(rows, w);
 for(int n= 0; n < rows; ++n) {
  K pw(1);  // n^j
  for(int j= 0; j <= e; ++j, pw*= K(n))
   for(int i= 0; i <= d; ++i) A[n][i * (e + 1) + j]= pw * a[n + i];
 }
 const Matrix<K> ker= kernel(A);
 for(int r= 0; r < ker.h; ++r) {
  bool lead= false;
  for(int j= 0; j <= e; ++j) lead|= ker[r][d * (e + 1) + j] != K();
  if(!lead) continue;
  std::vector<std::vector<K>> p(d + 1, std::vector<K>(e + 1));
  for(int i= 0; i <= d; ++i)
   for(int j= 0; j <= e; ++j) p[i][j]= ker[r][i * (e + 1) + j];
  return p;
 }
 return std::nullopt;
}
}  // namespace p_recursive
