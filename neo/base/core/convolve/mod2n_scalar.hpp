#pragma once
// 既定の 2^N を法とする畳み込みの核のスカラー版。mod2n.hpp と同じ口で、核を NttScalar にした Mod2N を置く。
// mod2n.hpp は既定の核 (AVX2 の ntt.hpp) を読むので、bundle が使っていない枝の include も展開すると
// 閉包が 64 KiB を超える。このヘッダは ntt_scalar.hpp だけを読むので、Codeforces の 64 KiB に収まる。
//   auto c= convolve<Mod2N>(a, b);  // vector<unsigned long long> どうしの積 mod 2^64
#include "neo/base/core/convolve/mod2n_kernel.hpp"
#include "neo/base/core/convolve/ntt_scalar.hpp"

using Mod2N= Mod2NKernel<NttScalar>;
