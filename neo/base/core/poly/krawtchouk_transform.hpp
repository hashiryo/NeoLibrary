#pragma once
// Krawtchouk 変換。
// 長さ d = N + 1 の列 f を、Σ_i f_i (1 - x)^i (1 + x)^(N - i) の係数列に移す。
//   krawtchouk_transform<Conv>(f)           // 変換した係数列 (f と同じ長さ)。空列なら空を返す
//   inverse_krawtchouk_transform<Conv>(f)   // 変換を元に戻す (2^N で割ったもの)
// 手間はテイラーシフトを 2 回呼ぶ O(M(d)) で、M は畳み込みの手間。
// K は体で、|f| は法 (標数) より小さいこと。逆変換は 2 が逆元を持つこと (法が 2 でないこと) も要る。
// 核はテンプレート引数 Conv で受け、省くと include した核のうち K を受け持つ既定の核になる。
#include <algorithm>
#include <cstddef>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/taylor_shift.hpp"

namespace krawtchouk_internal {
template <class K> K power(K a, std::size_t e) {
 K r= K(1);
 for (; e; e>>= 1) {
  if (e & 1) r*= a;
  a*= a;
 }
 return r;
}
}  // namespace krawtchouk_internal

template <class Conv= convolve_internal::Auto, class K>
std::vector<K> krawtchouk_transform(const std::vector<K>& f) {
 const int n= int(f.size()) - 1;
 if (n < 0) return {};
 // y = (1 - x)/(1 + x) とおくと (1 + x)^N f(y) = Σ_i f_i (1 - x)^i (1 + x)^(N - i) になる。
 // y - 1 = -2x/(1 + x) なので、f(1 + y) の係数に (-2)^i を掛けて逆順に並べ、x を 1 だけずらして x の係数に戻し、逆順に読む。
 const std::vector<K> shifted= taylor_shift<Conv>(f, K(1));
 std::vector<K> mirror(f.size());
 K scale= K(1);
 for (int i= 0; i <= n; ++i) mirror[n - i]= shifted[i] * scale, scale*= K(-2);
 std::vector<K> composed= taylor_shift<Conv>(mirror, K(1));
 std::reverse(composed.begin(), composed.end());
 return composed;
}

template <class Conv= convolve_internal::Auto, class K>
std::vector<K> inverse_krawtchouk_transform(const std::vector<K>& f) {
 if (f.empty()) return {};
 std::vector<K> res= krawtchouk_transform<Conv>(f);
 const K inv_two= K(2).inv();
 const K scale= krawtchouk_internal::power(inv_two, f.size() - 1);
 for (K& x: res) x*= scale;
 return res;
}
