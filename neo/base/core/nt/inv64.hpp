#pragma once
// 奇数の n の 2 進の逆元 inv64 と、v 2^{-c} mod M を返す Montgomery の還元 redc。
// neo/base/core/algebra/ZMod.hpp に同じ本文の写しがある。直すときは両方を直す。
namespace inv64_internal {
using u64= unsigned long long;
using u128= unsigned __int128;
// n は奇数。n^{-1} mod 2^64。
constexpr u64 inv64(u64 n) {
 u64 x= (3 * n) ^ 2, y= 1 - n * x;
 x*= 1 + y, y*= y;
 x*= 1 + y, y*= y;
 x*= 1 + y, y*= y;
 return x * (1 + y);
}
// v 2^{-c} mod M を [0, M] で返す。0 <= c <= 64、v <= M、M は奇数、Minv = M^{-1} mod 2^64。
constexpr u64 redc(u64 v, int c, u64 M, u64 Minv) {
 u128 t= (u128)v << (64 - c);
 u64 hi= u64(t >> 64), mh= u64((u128)(u64(t) * Minv) * M >> 64);
 return hi >= mh ? hi - mh : hi - mh + M;
}
}
