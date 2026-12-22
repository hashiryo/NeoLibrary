#pragma once
// 単独の NTT の核 (AVX2)。x86 は <immintrin.h>、ほかは SIMDe で、8 レーンの AVX2 の実装を同じソースで通す。
// このヘッダを include すると、その翻訳単位の既定の核 (convolve や fps の Conv) が NttSimd になる。口は ntt_common.hpp の Kernel にある。
// 1 つの翻訳単位に include する核は 1 本だけ (2 本目は下の印の検査でエラーになる)。
#include "neo/base/core/convolve/ntt_common.hpp"
#if NEO_NTT_KERNEL != NEO_NTT_KERNEL_NONE && NEO_NTT_KERNEL != NEO_NTT_KERNEL_AVX2
#error "NTT の核は 1 つの翻訳単位に 1 本だけ include してください"
#endif
#undef NEO_NTT_KERNEL
#define NEO_NTT_KERNEL NEO_NTT_KERNEL_AVX2
#include "neo/base/core/convolve/ntt_avx2_impl.hpp"

struct NttSimd: ntt_internal::Kernel<ntt_internal::Avx2> {};

namespace ntt_internal {
// 既定の核の型 (poly_roots などがテンプレート引数の既定に使う)。ntt_friendly でない法 (ZMod<0>、ZMod<2>) も型だけは引けるようにしておく (使う側が static_ntt_mod で弾く)。
template <unsigned P> struct default_ntt<ZMod<P>> {
 using type= NttSimd;
};
}  // namespace ntt_internal

// 既定の核。ntt_friendly な素数だけを受け持つ (この宣言が無いと、核を include し忘れたときに黙って Naive で動く)。
template <unsigned P> requires ntt_internal::ntt_friendly<P> NttSimd default_kernel(const ZMod<P>*);
