#pragma once
// 累乗の核。多倍長整数の 10^9 進法 (BigInt.hpp) と 2^32 進法 (BinaryBigInt.hpp) が、Garner の定数を作るのに
// 同じものを要るので、ここに 1 つ置く。公開の名前ではない。
// mod64.hpp の公開の pow_mod も、ここへ転送する。
namespace pow_mod_internal {
using u64= unsigned long long;
using u128= unsigned __int128;
// a^e mod p。p = 1 ならいつも 0 で、p >= 2 のときは 0^0 = 1。積は 128 bit で取り、p >= 2^32 でもあふれない。
constexpr u64 pow_mod(u64 a, u64 e, u64 p) {
 if(p == 1) return 0;
 u64 r= 1, b= a % p;
 for(; e; e>>= 1, b= u64(u128(b) * b % p))
  if(e & 1) r= u64(u128(r) * b % p);
 return r;
}
}  // namespace pow_mod_internal
