#pragma once
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/nt/factorial.hpp"
// ヤング図形 λ (行の長さの列 rows) の標準ヤング盤の個数 f^λ を、フック長の公式で求める。
//   f^λ = (Σ_i rows[i])! / ∏_{(i, j) ∈ λ} h(i, j)
//   h(i, j) = rows[i] - j + col[j] - i - 1  (col[j] は長さが j より大きい行の数)
// rows は広義単調減少 (先頭が 1 行目の長さ)。長さ 0 の行 (図形の外) は無視してよい。Z は ZMod などの体で、
// Σ rows < Z::mod() のときに使う (フック長も階乗も法より小さくなる)。法が素数でないときは、フック長が法と
// 互いに素でないと inv で止まる。
// すべてのフック長を掛けて 1 回の inv で割り、n! を掛ける。O(Σ rows + 行数) の時間と O(最長の行) の記憶
// (ほかに Factorial の表)。形ごとに 1 回呼ぶ部品なので、呼び出しごとに Factorial を組み直す。
// rows[i] = 1 が並ぶ形や正方形でも同じ手順で、フック長の積を全部の cell について取る。
template <class Z> Z hook_length_formula(const std::vector<int>& rows) {
 int k= 0, n= 0, w= 0;
 for(int i= 0; i < (int)rows.size(); ++i) {
  const int r= rows[i];
  assert(r >= 0);
  if(r == 0) continue;
  assert(k == i);                     // 長さ 0 の行は後ろにだけ
  assert(k == 0 || r <= rows[k - 1]);  // 広義単調減少
  k= i + 1, n+= r, w= std::max(w, r);
 }
 if(n == 0) return Z(1);
 std::vector<int> col(w, 0);
 for(int i= 0; i < k; ++i)
  for(int j= rows[i]; j--;) ++col[j];
 Z prod= Z(1);
 for(int i= 0; i < k; ++i) {
  const int ri= rows[i];
  for(int j= 0; j < ri; ++j) {
   const int h= ri - j + col[j] - i - 1;
   assert(h >= 1);
   prod*= Z(h);
  }
 }
 Factorial<Z> f(n);
 return f.fact(n) * prod.inv();
}
// Factorial の表を持ち回す版。f を先に n = Σ rows まで延ばしておけば、呼び出しごとに表を組み直さない
// (表は ensure で必要な分だけ延びる)。手順は上の関数と同じ。
template <class Z> Z hook_length_formula(const std::vector<int>& rows, Factorial<Z>& f) {
 int k= 0, n= 0, w= 0;
 for(int i= 0; i < (int)rows.size(); ++i) {
  const int r= rows[i];
  assert(r >= 0);
  if(r == 0) continue;
  assert(k == i);                     // 長さ 0 の行は後ろにだけ
  assert(k == 0 || r <= rows[k - 1]);  // 広義単調減少
  k= i + 1, n+= r, w= std::max(w, r);
 }
 if(n == 0) return Z(1);
 std::vector<int> col(w, 0);
 for(int i= 0; i < k; ++i)
  for(int j= rows[i]; j--;) ++col[j];
 Z prod= Z(1);
 for(int i= 0; i < k; ++i) {
  const int ri= rows[i];
  for(int j= 0; j < ri; ++j) {
   const int h= ri - j + col[j] - i - 1;
   assert(h >= 1);
   prod*= Z(h);
  }
 }
 return f.fact(n) * prod.inv();
}
