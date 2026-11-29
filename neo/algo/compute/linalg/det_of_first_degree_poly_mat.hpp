#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/algo/compute/linalg/characteristic_polynomial.hpp"
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/linalg/Matrix.hpp"
// 1 次式の行列 M0 + x M1 の行列式の係数 p_0, p_1, ..., p_n (det(M0 + x M1) = sum p_i x^i) を返す。
// T は体で、ZMod なら法は素数 (要の値で割るため)。浮動小数点数は、列の中で絶対値が最大の値を要に選ぶ。
// 列 p で、行 p 以降に M1 の値が 0 でない行があれば、その行を要にして M0 と M1 の行を同時に掃き出す
// (行の操作は行列式 (の多項式) を変えず、要の行を 1 / M1[p][p] 倍した分を det に掛けていく)。どの行も 0 なら、
// 列 p の M1 を M0 の列に写し、M0 の列 p から sum_{r<p} M1[r][p] M0 の列 r を引いたものを M1 の列 p に写す。
// この入れ替えは行列式を x 倍にするので、回数を cnt に数える。掃き出し終えると M1 は単位行列になり、
// det(M0 + x M1) = det * det(M0 + x I) なので、最後に M0 * (-1) の特性多項式 det(xI + M0) を求めて
// 下位 cnt 個の係数 (x^{cnt} で割った分) を落とし、det を掛ける。procon-judge の atcoder-abc323-g などで
// 書き比べた今の Library の版 (mylib/algebra/characteristic_polynomial.hpp) を、Matrix を NeoLibrary のものに直した写し。
template <class T> std::vector<T> det_of_first_degree_poly_mat(Matrix<T> M0, Matrix<T> M1) {
 assert(M0.h == M0.w), assert(M1.h == M1.w), assert(M0.h == M1.h);
 const int n= M0.h;
 const T zero= linalg_internal::zero<T>(), one= linalg_internal::one<T>();
 int cnt= 0;
 T det= one;
 for(int p= 0; p < n;) {
  int piv= p;
  if constexpr(std::is_floating_point_v<T>) {
   for(int r= p + 1; r < n; ++r)
    if(std::abs(M1[r][p]) > std::abs(M1[piv][p])) piv= r;
  } else
   while(piv < n && M1[piv][p] == zero) ++piv;
  if(piv == n || M1[piv][p] == zero) {
   if(++cnt > n) return std::vector<T>(n + 1);
   for(int r= p; r--;) {
    const T v= M1[r][p];
    M1[r][p]= zero;
    for(int i= 0; i < n; ++i) M0[i][p]-= v * M0[i][r];
   }
   for(int i= 0; i < n; ++i) std::swap(M0[i][p], M1[i][p]);
   continue;
  }
  if(piv != p) {
   det= -det;
   for(int i= 0; i < n; ++i) std::swap(M0[p][i], M0[piv][i]);
   for(int i= 0; i < n; ++i) std::swap(M1[p][i], M1[piv][i]);
  }
  const T v= M1[p][p], iv= one / v;
  det*= v;
  for(int i= 0; i < n; ++i) M0[p][i]*= iv;
  for(int i= 0; i < n; ++i) M1[p][i]*= iv;
  for(int r= 0; r < n; ++r)
   if(r != p) {
    const T f= M1[r][p];
    for(int i= 0; i < n; ++i) M0[r][i]-= f * M0[p][i];
    for(int i= 0; i < n; ++i) M1[r][i]-= f * M1[p][i];
   }
  ++p;
 }
 std::vector<T> poly= characteristic_polynomial(M0 * T(-1));
 poly.erase(poly.begin(), poly.begin() + cnt);
 for(T& x: poly) x*= det;
 poly.resize(n + 1);
 return poly;
}
