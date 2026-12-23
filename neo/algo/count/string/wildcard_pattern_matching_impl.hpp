#pragma once
#include <string>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"
#include "neo/base/core/util/alloc.hpp"
// ワイルドカード一致の本体。'*' は任意の 1 文字に一致する。
// このヘッダは核を読まないので、既定の核 (ntt.hpp) を読む wildcard_pattern_matching.hpp と、
// スカラーの核 (ntt_scalar.hpp) を読む wildcard_pattern_matching_scalar.hpp の両方から読む。
// 核のヘッダを先に読んでいないとき (NEO_NTT_KERNEL が NONE) は何も置かない。単独で組めるようにするためで、
// このヘッダを直接読んで関数を呼ぶことはできない (2 つの入口のどちらかを読む)。
// s の各位置 i について、s[i, i + |t|) が t に一致するかを返す。
// 返す配列は長さ |s| - |t| + 1 で、一致する位置が 1、しない位置が 0。
// t が空なら |s| + 1 個の 1 を返し、|t| > |s| なら空を返す。
// 文字は 'a' から 'z' と '*' だけを想定する (それ以外の文字は値が変わる)。
// 一致の判定は、法 998244353 で
//   F(i) = Σ_j p_j q_{i+j} (s_{i+j} - t_j)^2
// を 3 本の相関で求め、F(i) = 0 かで見る。
// p_j は t[j] が '*' でない印、q_k は s[k] が '*' でない印で、文字は 1 から 26 の値。
// 展開すると F(i) = Σ q s^2 p - 2 Σ q s p t + Σ q p t^2 になる。
// p か q が 0 の項は 0 なので、'*' の位置の差は F に寄与しない。
// |t| < 1.5×10^6 なら 25^2 * |t| が法 998244353 より小さく、mod で 0 かをそのまま一致の判定に使える。
#if NEO_NTT_KERNEL != NEO_NTT_KERNEL_NONE
namespace wildcard_pattern_matching_internal {
// 型が短いときの道。middle_product 3 回 (短ければ素朴に掛ける)。
inline std::vector<char> by_products(const std::string& s, const std::string& t) {
 using Z= ZMod<998244353>;
 const int n= int(s.size()), m= int(t.size());
 std::vector<Z> s_sq(n), s_s(n), s_mask(n);
 for(int k= 0; k < n; ++k) {
  if(s[k] == '*') continue;
  const unsigned v= unsigned(s[k] - 'a' + 1);
  s_mask[k]= Z::raw(1), s_s[k]= Z::raw(v), s_sq[k]= Z::raw(v * v);
 }
 std::vector<Z> t_mask(m), t_twice(m), t_sq(m);
 for(int j= 0; j < m; ++j) {
  if(t[j] == '*') continue;
  const unsigned v= unsigned(t[j] - 'a' + 1);
  t_mask[j]= Z::raw(1), t_twice[j]= Z::raw(2 * v), t_sq[j]= Z::raw(v * v);
 }
 const std::vector<Z> c1= middle_product(s_sq, t_mask);
 const std::vector<Z> c2= middle_product(s_s, t_twice);
 const std::vector<Z> c3= middle_product(s_mask, t_sq);
 std::vector<char> ans(n - m + 1);
 for(int i= 0; i <= n - m; ++i) ans[i]= (c1[i] - c2[i] + c3[i]) == Z() ? 1 : 0;
 return ans;
}
}  // namespace wildcard_pattern_matching_internal
inline std::vector<char> wildcard_pattern_matching(const std::string& s, const std::string& t) {
 using Z= ZMod<998244353>;
 const int n= int(s.size()), m= int(t.size());
 if(m == 0) return std::vector<char>(n + 1, 1);
 if(n < m) return {};
 // S 側 (位置 k): q s^2、q s、q。T 側 (位置 j): p、-2 p t、p t^2 (反転して置く)。
 // 3 組の積の和が F なので、6 本を変換し、積の和をまとめて 1 回だけ逆変換する (3 回の middle_product だと変換が 9 回)。
 using Ntt= kernel_t<convolve_internal::Auto, Z>;
 int l= 64;
 while(l < n) l<<= 1;  // 長さ l の巡回の積の m - 1 次から n - 1 次は、折り返した項が入らない
 if(m < 60 || (998244353 - 1) % unsigned(l) != 0) return wildcard_pattern_matching_internal::by_products(s, t);
 std::vector<Z, alloc_internal::Alloc<Z>> buf(std::size_t(l) * 6);  // 大きい表は huge page に置く
 Z *const a0= buf.data(), *const a1= a0 + l, *const a2= a1 + l, *const b0= a2 + l, *const b1= b0 + l, *const b2= b1 + l;
 for(int k= 0; k < n; ++k) {
  if(s[k] == '*') continue;
  const unsigned v= unsigned(s[k] - 'a' + 1);
  a0[k]= Z::raw(v * v), a1[k]= Z::raw(v), a2[k]= Z::raw(1);
 }
 for(int j= 0; j < m; ++j) {
  if(t[j] == '*') continue;
  const unsigned v= unsigned(t[j] - 'a' + 1);
  b0[m - 1 - j]= Z::raw(1), b1[m - 1 - j]= Z::raw(998244353 - 2 * v), b2[m - 1 - j]= Z::raw(v * v);
 }
 const int pad= m <= l / 2 ? l / 2 : 0;
 for(Z* a: {a0, a1, a2}) Ntt::forward(a, l);
 for(Z* b: {b0, b1, b2}) Ntt::forward(b, l, pad);
 const Z* const as[3]= {a0, a1, a2};
 const Z* const bs[3]= {b0, b1, b2};
 Ntt::product_sum(a0, as, bs, 3, l);
 std::vector<char> ans(n - m + 1);
 for(int i= 0; i <= n - m; ++i) ans[i]= a0[m - 1 + i] == Z() ? 1 : 0;
 return ans;
}
#endif
