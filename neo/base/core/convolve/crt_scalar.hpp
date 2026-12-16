#pragma once
// 既定の多素数の核のスカラー版。crt.hpp と同じ口で、核を NttScalar にした Crt を置く。
// crt.hpp は既定の核 (AVX2 の ntt.hpp) を読むので、bundle が使っていない枝の include も展開すると
// 閉包が 64 KiB を超える。このヘッダは ntt_scalar.hpp だけを読むので、Codeforces の 64 KiB に収まる。
// crt.hpp の代わりにこのヘッダを読むと、Crt が CrtEngine<NttScalar> になる。名前は crt.hpp と同じ Crt。
#include "neo/base/core/convolve/crt_engine.hpp"
#include "neo/base/core/convolve/ntt_scalar.hpp"

using Crt= CrtEngine<NttScalar>;

// 既定の核。Ntt に使える素数は ntt_friendly の付いた宣言 (ntt_scalar.hpp) が優先される。
template <unsigned M> Crt default_kernel(const ZMod<M>*);
// 既定の多素数の核。Hurwitz 級数環の道具が、合成数の法の道で使うエンジンをこの宣言から探す。
template <unsigned M> Crt default_crt_engine(const ZMod<M>*);
