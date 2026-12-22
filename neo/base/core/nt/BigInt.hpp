#pragma once
// 多倍長整数。10^9 進で持つので、10 進の文字列との変換が桁数に比例する。本体は basic_bigint.hpp にある。
// 桁数の多い 16 進の入出力や、シフトとビットごとの演算を使うときは、2^32 進の BinaryBigInt.hpp。
#include "neo/base/core/nt/basic_bigint.hpp"
using BigInt= BasicBigInt<1000000000>;
