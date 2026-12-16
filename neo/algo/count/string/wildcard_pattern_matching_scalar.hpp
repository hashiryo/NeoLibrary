#pragma once
// ワイルドカード一致のスカラー版。本体は wildcard_pattern_matching_impl.hpp で、このヘッダはスカラーの核
// (ntt_scalar.hpp) だけを読むので、閉包が Codeforces の 64 KiB に収まる。ntt.hpp は読まない。
// wildcard_pattern_matching.hpp の代わりにこのヘッダを読むと、関数の名前と引数はそのままで核だけが変わる。
#include "neo/base/core/convolve/ntt_scalar.hpp"
#include "neo/algo/count/string/wildcard_pattern_matching_impl.hpp"
