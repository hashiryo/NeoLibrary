#pragma once
// 列の要素ごとの計算。冪級数の道具が、変換の前後で使う。
//   mul_index、div_index: i 番目に添字 first + i を掛ける、または割る。微分 (x f') と積分。
//   div_each: 列を、別の列で割る。
//   add_sub: 2 つの列を足し、1 つの列を引く。
// SIMD を true にすると、30 bit 以下の奇数を法とする ZMod を 8 レーンで回す。GCC の -O2 は、ZMod の掛け算も、別の列と重なるかもしれない足し算と引き算も、1 要素ずつ回すので、x64 では冪級数の時間の 1〜2 割を占める。
#include <algorithm>
#include <type_traits>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"

// AVX2 の実装は別のファイルに置き、スカラーの核を先に選んだときは読まない (提出用の展開で、使わない分を外せるように)。
template <unsigned P> struct ElementwiseAvx2;
#if NEO_NTT_KERNEL != NEO_NTT_KERNEL_SCALAR
#include "neo/base/core/convolve/ntt_avx2_elementwise.hpp"
#endif

namespace elementwise_internal {
using u32= unsigned;
template <class K> struct lanes_mod {
 static constexpr unsigned mod= 0;
};
template <unsigned P> struct lanes_mod<ZMod<P>> {
 static constexpr unsigned mod= P % 2 && P < (1u << 30) ? P : 0;
};
}  // namespace elementwise_internal

// out[i] = a[i] (first + i) c (0 <= i < n)。out は a と同じでもよい。
template <bool SIMD= false, class K> void mul_index(K* out, const K* a, int n, int first, K c= K(1)) {
 using namespace elementwise_internal;
 using elementwise_internal::u32;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
 if constexpr (constexpr unsigned P= lanes_mod<K>::mod; SIMD && P) ElementwiseAvx2<P>::mul(reinterpret_cast<u32*>(out), reinterpret_cast<const u32*>(a), n, first, u32(c.val()));
 else
  for (int i= 0; i < n; ++i) out[i]= a[i] * (K(first + i) * c);
}
// a[i] を first + i で割る (0 <= i < n)。どの添字も逆元を持つこと (first >= 1 で、first + n は法の最小の素因数以下)。
template <bool SIMD= false, class K> void div_index(K* a, int n, int first) {
 using namespace elementwise_internal;
 using elementwise_internal::u32;
 if constexpr (constexpr unsigned P= lanes_mod<K>::mod; SIMD && P)
  if (n >= 64) return ElementwiseAvx2<P>::div_index(reinterpret_cast<u32*>(a), n, unsigned(first));  // 短い列では、32 本の列をまとめる費用の方が大きい
 std::vector<K> pre(n);
 K s= K(1);
 for (int i= 0; i < n; ++i) pre[i]= s, s*= K(first + i);
 s= s.inv();
 for (int i= n; i--; s*= K(first + i)) a[i]*= s * pre[i];
}
// a[i] を b[i] で割る (0 <= i < n)。b の値はどれも逆元を持つこと。
template <bool SIMD= false, class K> void div_each(K* a, const K* b, int n) {
 using namespace elementwise_internal;
 using elementwise_internal::u32;
 if constexpr (constexpr unsigned P= lanes_mod<K>::mod; SIMD && P)
  if (n >= 64) return ElementwiseAvx2<P>::div_each(reinterpret_cast<u32*>(a), reinterpret_cast<const u32*>(b), n);
 std::vector<K> pre(n);
 K s= K(1);
 for (int i= 0; i < n; ++i) pre[i]= s, s*= b[i];
 s= K(1) / s;
 for (int i= n; i--; s*= b[i]) a[i]*= s * pre[i];
}
// out[i] = a[i] + b[i] - c[i] (0 <= i < n)。null を渡した列は 0 とみなす。out は、どれかと同じでもよい。
template <bool SIMD= false, class K> void add_sub(K* out, int n, const std::type_identity_t<K>* a, const std::type_identity_t<K>* b, const std::type_identity_t<K>* c) {
 using namespace elementwise_internal;
 using elementwise_internal::u32;
 if constexpr (constexpr unsigned P= lanes_mod<K>::mod; SIMD && P) ElementwiseAvx2<P>::add_sub(reinterpret_cast<u32*>(out), n, reinterpret_cast<const u32*>(a), reinterpret_cast<const u32*>(b), reinterpret_cast<const u32*>(c));
 else
  for (int i= 0; i < n; ++i) out[i]= (a ? a[i] : K()) + (b ? b[i] : K()) - (c ? c[i] : K());
}
