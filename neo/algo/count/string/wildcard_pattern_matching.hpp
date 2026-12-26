#pragma once
// ワイルドカード一致。'*' は任意の 1 文字に一致する。本体は wildcard_pattern_matching_impl.hpp。
// このヘッダは既定の核 (AVX2 の ntt.hpp) を読む。先に ntt_scalar.hpp を読んでいれば、ntt.hpp を読まずに
// スカラーの核で回る (Codeforces の 64 KiB 用。bundle は使っていない枝の include も展開するので、
// Codeforces では代わりに wildcard_pattern_matching_scalar.hpp を読む)。
#include "neo/base/core/convolve/ntt_common.hpp"
#if NEO_NTT_KERNEL != NEO_NTT_KERNEL_SCALAR
#include "neo/base/core/convolve/ntt.hpp"
#include "neo/base/core/util/simd.hpp"
#endif
#include "neo/algo/count/string/wildcard_pattern_matching_impl.hpp"
