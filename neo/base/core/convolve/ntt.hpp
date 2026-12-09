#pragma once
// 既定の核。AVX2 の核 (NttSimd) を読み、Ntt の名前を付ける。分岐は書かない。
// 速さの要る提出はこのヘッダを読み、Codeforces の 64 KB に収めたい提出は ntt_scalar.hpp を読んで
// NttScalar を名指しする。核どうしは 1 つの翻訳単位に置けない (2 本目はエラーになる)。
#include "neo/base/core/convolve/ntt_simd.hpp"

using Ntt= NttSimd;
