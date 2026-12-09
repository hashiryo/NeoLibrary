#pragma once
// AVX2 の intrinsics の入口。x86_64 なら <immintrin.h>、ほかは SIMDe の <simde/x86/avx2.h> を読む。
// SIMDe の関数を intrinsics の名前で使うには、組む側が SIMDE_ENABLE_NATIVE_ALIASES を定義する。
// x86 は AVX2 を土台にし、ほかの処理系は SIMDe で同じソースを同じ道に通す。
// SIMD を使うヘッダは、機能マクロ (__AVX2__、__BMI2__ など) ではなく NEO_SIMD を見る。
// 機能マクロは pragma のあとでも立たないことがある (GCC 13 以前の C++) ため。
// fma と clmul もここで読む (mertens と GF2p64 が手で読んでいたものを畳んだ)。
#ifdef __x86_64__
#include <immintrin.h>
#else
#include <simde/x86/avx2.h>
#include <simde/x86/fma.h>
#include <simde/x86/clmul.h>
#endif
#define NEO_SIMD 1
