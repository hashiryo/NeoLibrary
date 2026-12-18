#pragma once
// splitmix64 の式。乱数を作るヘッダが使う、生成器の SplitMix64 と、値の仕上げだけの mix。
// 公開の名前ではない。<random> は読まない。
namespace splitmix64_internal {
using u64= unsigned long long;
// 値の仕上げだけ。状態に 0x9e3779b97f4a7c15 を足すのは生成器の側で行う。
[[gnu::always_inline]] inline constexpr u64 mix(u64 z) {
 z= (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
 z= (z ^ (z >> 27)) * 0x94d049bb133111ebull;
 return z ^ (z >> 31);
}
// 状態に 0x9e3779b97f4a7c15 を足してから仕上げ、64 bit の値を 1 つ作る。同じ種からは同じ列が出る。
struct SplitMix64 {
 u64 x;
 SplitMix64()= default;
 explicit constexpr SplitMix64(u64 seed): x(seed) {}
 [[gnu::always_inline]] constexpr u64 next() {
  u64 z= (x+= 0x9e3779b97f4a7c15ull);
  return mix(z);
 }
};
}  // namespace splitmix64_internal
