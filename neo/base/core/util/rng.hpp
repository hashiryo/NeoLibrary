#pragma once
#include <random>
// 提出から使う一様な乱数。状態はこのヘッダの中の inline の変数に 1 つ持ち、最初に使ったときに random_device で種を決める。
// rng() は 64 bit 全体から、rng(lim) は 0 以上 lim 未満から、rng(l, r) は l 以上 r 未満から選ぶ。
// 状態はプロセスで 1 つなので、スレッドを分けて使うときは各自で持つ。
namespace rng_internal {
using u64= unsigned long long;
using u128= unsigned __int128;
// 状態。0 だと xorshift が 0 のままになるので、random_device の値を奇数倍して作る。
inline u64 state= 10150724397891781847ull * std::random_device{}();
// xorshift (シフト 2 回)。今の Library の rng と同じ漸化式。
[[gnu::always_inline]] inline u64 draw() {
 state^= state << 7;
 state^= state >> 9;
 return state;
}
}
// 64 bit 全体から一様に選ぶ。
[[gnu::always_inline]] inline unsigned long long rng() { return rng_internal::draw(); }
// 0 以上 lim 未満から一様に選ぶ。lim >= 1。lim で割った余りではなく、128 bit の積の上位で写すので、偏りは 2^-64 より小さい。
[[gnu::always_inline]] inline unsigned long long rng(unsigned long long lim) { return (unsigned long long)((rng_internal::u128)rng_internal::draw() * lim >> 64); }
// l 以上 r 未満から一様に選ぶ。r > l。
[[gnu::always_inline]] inline long long rng(long long l, long long r) { return l + (long long)rng((unsigned long long)(r - l)); }
