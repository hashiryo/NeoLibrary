#pragma once
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
// ZMod<M> の値の列 2 本の内積。法 M は 1 <= M < 2^30。
// 入口でどちらの値も M 未満に直してから、積を 16 個ずつ u64 にため、ZMod の整数からの変換で 1 回だけ還元する。
// ZMod は値を 2M 未満で持つので、そのままでは 16 個ためられない (4M^2 * 16 があふれる)。M < 2^30 なら
// M 未満の値の積 16 個は u64 に収まる ((M - 1)^2 * 16 < 2^64)。呼ぶ側に値の約束は課さない。
// ZMod の private な中身 (X() など) は使わないので、法が実行時でも定数でも同じ道を通る。
template <class Z> requires is_zmod_v<Z>
[[gnu::always_inline]] inline Z dot(const Z* a, const Z* b, std::size_t n) {
 using u64= unsigned long long;
 Z s= Z(0);
 std::size_t k= 0;
 for(; k + 16 <= n; k+= 16) {
  u64 t= 0;
  for(std::size_t j= 0; j < 16; ++j) t+= u64(a[k + j].val()) * u64(b[k + j].val());
  s+= Z(t);
 }
 u64 t= 0;
 for(; k < n; ++k) t+= u64(a[k].val()) * u64(b[k].val());
 s+= Z(t);
 return s;
}
// 同じ長さの列どうしの内積。
template <class Z> requires is_zmod_v<Z>
inline Z dot(const std::vector<Z>& a, const std::vector<Z>& b) {
 assert(a.size() == b.size());
 return dot(a.data(), b.data(), a.size());
}
