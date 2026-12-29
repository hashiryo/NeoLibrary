#pragma once
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>
#include "neo/base/core/util/rng.hpp"
#include "neo/base/ds/string/RollingHash.hpp"
// 2 次元のローリングハッシュ (仮の名前)。文字の格子 H 行 W 列の前計算から、任意の部分長方形 [xl, xr) x [yl, yr) のハッシュを
// O(1) で返す。法は RollingHash と同じ 2^61 - 1 で、行と列に別の基数 B1、B2 を使う。
// 基数はプロセスごとに乱択し、すべてのインスタンスで同じものを使うので、別々に作った格子のハッシュも比べられる。
// 値は RollingHash と同じように、文字列の版は文字を unsigned char の値、std::vector<T> の版は T の値を法で割った余りとして扱う。
// ハッシュの重みは部分長方形の中の行と列の位置で決まるので、同じ大きさの 2 つの部分長方形のハッシュだけが比べられる。
namespace rolling_hash_2d_internal {
using u64= std::uint64_t;
using rolling_hash_internal::M;
using rolling_hash_internal::add;
using rolling_hash_internal::mul;
using rolling_hash_internal::sub;
// 行と列の基数。256 から M - 257 の間の乱択の値で、等しくないことを確かめる。
inline std::pair<u64, u64> bases() {
 static const std::pair<u64, u64> b= [] {
  const u64 b1= 256 + rng(M - 512);
  u64 b2= 256 + rng(M - 512);
  while(b2 == b1) b2= 256 + rng(M - 512);
  return std::pair<u64, u64>{b1, b2};
 }();
 return b;
}
}  // namespace rolling_hash_2d_internal
class RollingHash2D {
 int h= 0, w= 0, stride= 0;
 std::vector<std::uint64_t> a, pw1, pw2;
 template <class F> void build(int h_, int w_, F&& val) {
  using namespace rolling_hash_2d_internal;
  using rolling_hash_2d_internal::M, rolling_hash_2d_internal::add, rolling_hash_2d_internal::mul, rolling_hash_2d_internal::sub;
  h= h_, w= w_, stride= w + 1;
  const auto [b1, b2]= bases();
  pw1.resize(h + 1), pw2.resize(w + 1);
  pw1[0]= 1, pw2[0]= 1;
  for(int i= 0; i < h; ++i) pw1[i + 1]= mul(pw1[i], b1);
  for(int j= 0; j < w; ++j) pw2[j + 1]= mul(pw2[j], b2);
  a.assign(std::size_t(h + 1) * stride, 0);
  for(int x= 0; x < h; ++x) {
   const std::size_t row= std::size_t(x + 1) * stride, prev= std::size_t(x) * stride;
   std::uint64_t rh= 0;
   for(int y= 0; y < w; ++y) {
    rh= add(mul(rh, b2), val(x, y) % M);
    a[row + y + 1]= add(mul(a[prev + y + 1], b1), rh);
   }
  }
 }
 public:
 RollingHash2D()= default;
 explicit RollingHash2D(const std::vector<std::string>& g) {
  const int hs= g.size(), ws= hs ? g[0].size() : 0;
  build(hs, ws, [&](int x, int y) { return std::uint64_t((unsigned char)g[x][y]); });
 }
 template <class T> explicit RollingHash2D(const std::vector<std::vector<T>>& g) {
  const int hs= g.size(), ws= hs ? g[0].size() : 0;
  build(hs, ws, [&](int x, int y) { return rolling_hash_internal::residue(g[x][y]); });
 }
 int height() const { return h; }
 int width() const { return w; }
 // [xl, xr) x [yl, yr) のハッシュ。0 <= xl <= xr <= h、0 <= yl <= yr <= w。
 [[gnu::always_inline]] std::uint64_t get(int xl, int xr, int yl, int yr) const {
  using namespace rolling_hash_2d_internal;
  using rolling_hash_2d_internal::M, rolling_hash_2d_internal::add, rolling_hash_2d_internal::mul, rolling_hash_2d_internal::sub;
  assert(0 <= xl && xl <= xr && xr <= h);
  assert(0 <= yl && yl <= yr && yr <= w);
  const std::uint64_t p1= pw1[xr - xl], p2= pw2[yr - yl];
  const std::size_t bot= std::size_t(xr) * stride, top= std::size_t(xl) * stride;
  const std::uint64_t r1= sub(a[bot + yr], mul(a[bot + yl], p2));
  const std::uint64_t r0= sub(a[top + yr], mul(a[top + yl], p2));
  return sub(r1, mul(r0, p1));
 }
};
