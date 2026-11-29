#pragma once
// AVX2 の intrinsics の入口。x86_64 なら <immintrin.h>、ほかは SIMDe の <simde/x86/avx2.h> を読む。
// SIMDe の関数を intrinsics の名前で使うには、組む側が SIMDE_ENABLE_NATIVE_ALIASES を定義する。
#ifdef __x86_64__
#include <immintrin.h>
#else
#include <simde/x86/avx2.h>
#endif
