#pragma once
// 既定の多素数の核。任意の法 (素数でも合成数でもよい) の畳み込みを、いくつかの素数で NTT の核を回して求め、
// Garner の方法で法 M の値に戻す。本体は crt_engine.hpp の CrtEngine<Kern> にあり、ここは既定の Crt を置くだけ。
// 核は、このヘッダより先に include した核のヘッダで決まる。ntt.hpp を読んだか、どれも読んでいないときは
// CrtEngine<Ntt> (AVX2) で、ntt_scalar.hpp を先に読んだときは CrtEngine<NttScalar> になる。
// 後者のときは ntt.hpp を読まないので、閉包が大きくならない (Codeforces の 64 KiB 用)。
// 素数の本数は値の上界から選ぶ。上界が素数の積で覆えない大きさは Naive に回す。
// 位の高い使い方として、素数ごとの畳み込みの前後に掛け算を挟む道 (each と garner) を持つ。Hurwitz 級数環の積
// (neo/base/core/poly/hurwitz.hpp) が、二項係数を素因数に分けて戻すのに使う。
// 口はほかの核と同じ convolve_range<ZMod<M>>(a, n, b, m, lo, hi, out)。K は ZMod (M は素数でも合成数でもよい)。
#include "neo/base/core/convolve/crt_engine.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"
#if NEO_NTT_KERNEL == NEO_NTT_KERNEL_SCALAR
using Crt= CrtEngine<NttScalar>;
#else
#include "neo/base/core/convolve/ntt.hpp"
using Crt= CrtEngine<Ntt>;
#endif

// 既定の核。Ntt に使える素数は ntt_friendly の付いた宣言 (ntt_simd.hpp か ntt_scalar.hpp) が優先される。
template <unsigned M> Crt default_kernel(const ZMod<M>*);
// 既定の多素数の核。Hurwitz 級数環の道具が、合成数の法の道で使うエンジンをこの宣言から探す。
template <unsigned M> Crt default_crt_engine(const ZMod<M>*);
