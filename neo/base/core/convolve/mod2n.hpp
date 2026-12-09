#pragma once
// 既定の 2^N を法とする畳み込みの核。いまは N = 64 だけ (unsigned long long のラップアラウンド)。
// 本体は mod2n_kernel.hpp の Mod2NKernel<Kern> にあり、ここは既定の Mod2N を置くだけ。
//   auto c = convolve<Mod2N>(a, b);  // vector<unsigned long long> どうしの積 mod 2^64
// 核を替えるときは、mod2n_kernel.hpp と ntt_scalar.hpp を読んで Mod2NKernel<NttScalar> と書く。
#include "neo/base/core/convolve/mod2n_kernel.hpp"
#include "neo/base/core/convolve/ntt.hpp"

using Mod2N= Mod2NKernel<Ntt>;
