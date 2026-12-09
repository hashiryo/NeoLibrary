#pragma once
// 累乗の核。多倍長整数の 10^9 進法 (BigInt.hpp) と 2^32 進法 (BinaryBigInt.hpp) が、Garner の定数を作るのに
// 同じものを要るので、ここに 1 つ置く。公開の名前ではない。
namespace pow_mod_internal {
using u64= unsigned long long;
// a^e mod p。
constexpr u64 pow_mod(u64 a, u64 e, u64 p) {
 u64 r= 1;
 while (e) {
  if (e & 1) r= r * a % p;
  a= a * a % p, e>>= 1;
 }
 return r;
}
}  // namespace pow_mod_internal
