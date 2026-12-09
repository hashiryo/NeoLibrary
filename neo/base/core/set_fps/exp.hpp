#pragma once
#include "neo/base/core/algebra/PlusTimes.hpp"
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/set_fps/generic.hpp"
#include "neo/base/core/set_fps/ranked_or64.hpp"
#include "neo/base/core/set_fps/ranked_xor.hpp"
#include "neo/base/core/set_fps/semiring_simd.hpp"
// 集合冪級数の exp(f) = sum_k f^k / k! (部分集合畳み込みの冪)。f の長さは 2 冪。
//   環: f[∅] = 0 が要る。法が奇数の ZMod (5 <= n <= 22) は rank 付きの XOR 変換の領域で 1 bit ずつ伸ばす速い核、32 bit と 64 bit の
//   整数 (法 2^64、32 bit は切り詰める) は OR のランク付きのゼータ変換の領域で伸ばす速い核、ほかの環はランク付きのゼータ変換。
//   どれも割り算を使わず O(n^2 2^n)。
//   引き算の無い半環 (MinPlus など、one が要る): h[∅] = 1、h[S] = sum_{S の最小の要素を含む T ⊆ S} f[T] h[S \ T]
//   (集合を塊に分ける和。MinPlus なら塊の費用の和の最小)。f[∅] は読まない。3^n。MinPlus、MaxPlus、MaxMin で値が 32 bit か
//   64 bit の符号付き整数なら、AVX2 の核 (semiring_simd.hpp) で行う。
// 構造 M はテンプレート引数で受ける。値の型 (vector<T>) から決める口は、PlusTimes<T> (普通の + と ×) として読む。
namespace sps {
template <class M> std::vector<typename M::T> exp(const std::vector<typename M::T>& f) {
 using T= typename M::T;
 const int n= sps_xor_internal::log2_size<T>(f.size());
 if constexpr(Ring<M>) {
  const T zero= M::zero();
  if constexpr(sps_xor_internal::is_zmod<T>::value) {
   if(sps_xor_internal::fast<T>(n, 5)) {
    assert(f[0] == zero);
    std::vector<T> h(f.size());
    const sps_xor_internal::MK k(T::mod());
    sps_xor_internal::dispatch<5>(n, [&]<int N>() { sps_xor_internal::exp_n<N>(sps_xor_internal::raw(f), sps_xor_internal::raw(h), k); });
    return h;
   }
  }
  if constexpr(sps_or64_internal::fits<T>) {
   assert(f[0] == zero);
   return sps_or64_internal::run<false>(f, n);
  }
  return sps_generic::exp(f);
 } else return sps_semi_internal::exp<M>(f);
}
// 値の型から構造を決める口。
template <class T> std::vector<T> exp(const std::vector<T>& f) { return exp<PlusTimes<T>>(f); }
}  // namespace sps
