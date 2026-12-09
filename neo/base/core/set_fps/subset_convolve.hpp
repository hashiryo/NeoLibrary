#pragma once
#include "neo/base/core/algebra/PlusTimes.hpp"
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/set_fps/generic.hpp"
#include "neo/base/core/set_fps/ranked_xor.hpp"
#include "neo/base/core/set_fps/semiring_simd.hpp"
// 部分集合畳み込み h[S] = sum_{T ⊆ S} f[T] g[S \ T]。f と g は同じ 2 冪の長さ 2^n。
//   法が奇数の ZMod (4 <= n <= 22): rank 付きの XOR 変換の速い核 (ranked_xor.hpp)。O(n^2 2^n)。
//   ほかの環 (構造が引き算 sub を持つ): ランク付きのゼータ変換 (割り算を使わない)。O(n^2 2^n)。
//   引き算の無い半環 (MinPlus、MaxPlus など): 3^n で足す。MinPlus、MaxPlus、MaxMin で値が 32 bit か 64 bit の符号付き整数なら、
//   添字の下の bit を AVX2 のレーンに置く核 (semiring_simd.hpp) で行う。
// 構造 M はテンプレート引数で受ける。値の型 (vector<T>) から決める口は、PlusTimes<T> (普通の + と ×) として読む。
namespace sps {
template <class M> std::vector<typename M::T> convolve(const std::vector<typename M::T>& f, const std::vector<typename M::T>& g) {
 using T= typename M::T;
 const int n= sps_xor_internal::log2_size<T>(f.size());
 assert(f.size() == g.size());
 if constexpr(sps_xor_internal::is_zmod<T>::value) {
  if(sps_xor_internal::fast<T>(n, 4)) {
   std::vector<T> h(f.size());
   const sps_xor_internal::MK k(T::mod());
   sps_xor_internal::dispatch<4>(n, [&]<int N>() { sps_xor_internal::convolve_n<N>(sps_xor_internal::raw(f), sps_xor_internal::raw(g), sps_xor_internal::raw(h), k); });
   return h;
  }
 }
 if constexpr(Ring<M>) return sps_generic::convolve(f, g);
 else return sps_semi_internal::convolve<M>(f, g);
}
// 値の型から構造を決める口。
template <class T> std::vector<T> convolve(const std::vector<T>& f, const std::vector<T>& g) { return convolve<PlusTimes<T>>(f, g); }
}  // namespace sps
