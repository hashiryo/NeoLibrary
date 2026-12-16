#pragma once
// 既定の 2^N を法とする畳み込みの核。いまは N = 64 だけ (unsigned long long のラップアラウンド)。
// 本体は mod2n_kernel.hpp の Mod2NKernel<Kern> にあり、ここは既定の Mod2N を置くだけ。
//   auto c = convolve<Mod2N>(a, b);  // vector<unsigned long long> どうしの積 mod 2^64
// 核は、このヘッダより先に include した核のヘッダで決まる。ntt_scalar.hpp を先に読んだときは
// Mod2NKernel<NttScalar> で、ntt.hpp を読まない (Codeforces の 64 KiB 用)。ntt.hpp を読んだか、
// どれも読んでいないときは Mod2NKernel<Ntt> (AVX2)。
#include "neo/base/core/convolve/mod2n_kernel.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"
#if NEO_NTT_KERNEL == NEO_NTT_KERNEL_SCALAR
using Mod2N= Mod2NKernel<NttScalar>;
#else
#include "neo/base/core/convolve/ntt.hpp"
using Mod2N= Mod2NKernel<Ntt>;
#endif
