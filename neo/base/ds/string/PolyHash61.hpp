#pragma once
#include <cstdint>
#include "neo/base/ds/string/RollingHash.hpp"
// 連結した列の多項式ハッシュのモノイド monoid::PolyHash61。
// 値は前向きのハッシュ h、後ろ向きのハッシュ hr、基数の長さ乗 p を持ち、op((h1, hr1, p1), (h2, hr2, p2)) = (h1 p2 + h2, hr2 p1 + hr1, p1 p2)、ti() = (0, 0, 1)。法は 2^61 - 1。
// 基数は RollingHash::base() (プロセスごとの乱択の値) を使うので、SegmentTree に載せたときの区間 [l, r) の h は、同じ列を RollingHash に
// 渡した get(l, r) の値と一致する。値の型 T は == を持つ。
// hr は区間を逆から読んだハッシュで、回文の判定に使える (区間 [l, m) の h と区間 [m2, r) の hr を比べる)。
// 1 文字の書き換えは SegmentTree::set で、そのあとの部分列の比較は prod で O(log n)。
// SegmentTree は値が 24 byte なので二分木の汎用の形で受ける。
// 永続文字列 PersistentString は、この基数を共有した同じ形のハッシュを内部に持つ。
namespace monoid {
struct PolyHash61 {
 static constexpr std::uint64_t MOD= (std::uint64_t(1) << 61) - 1;
 struct T {
  std::uint64_t h, hr, p;
  bool operator==(const T& o) const { return h == o.h && hr == o.hr && p == o.p; }
 };
 static constexpr T ti() { return {0, 0, 1}; }
 [[gnu::always_inline]] static std::uint64_t mul(std::uint64_t a, std::uint64_t b) {
  const unsigned __int128 t= (unsigned __int128)a * b;
  const std::uint64_t r= (std::uint64_t(t) & MOD) + std::uint64_t(t >> 61);
  return r >= MOD ? r - MOD : r;
 }
 [[gnu::always_inline]] static std::uint64_t add(std::uint64_t a, std::uint64_t b) {
  const std::uint64_t r= a + b;
  return r >= MOD ? r - MOD : r;
 }
 [[gnu::always_inline]] static std::uint64_t sub(std::uint64_t a, std::uint64_t b) { return a >= b ? a - b : a + MOD - b; }
 [[gnu::always_inline]] static T op(T a, T b) { return {add(mul(a.h, b.p), b.h), add(mul(b.hr, a.p), a.hr), mul(a.p, b.p)}; }
 // 1 項だけの値。ハッシュは v を法で割った余り、後ろ向きも同じ、基数の長さ乗は基数。
 // 文字列の文字 c は from_char(c)、std::vector<T> の値は single(v) で作る。
 [[gnu::always_inline]] static T single(std::uint64_t v) {
  const std::uint64_t x= v % MOD;
  return {x, x, RollingHash::base()};
 }
 [[gnu::always_inline]] static T from_char(char c) { return single(std::uint64_t((unsigned char)c)); }
};
}
