#pragma once
// 分割数。p(k) は k を順序を区別せずに 1 以上の和に分ける分け方の数で、母関数は Π_{j>=1} (1 - x^j)^{-1}。
//   partition_function<K, Conv>(n): p(0), p(1), ..., p(n) の n + 1 項 (オフライン)。O(M(n))。
//   relaxed::RelaxedPartitionFunction<K, Conv>: p(0), p(1), ... を 1 つずつ返す (オンライン)。O(n log^2 n)。
// オフラインは五角数定理を使う。Π_j (1 - x^j) = Σ_{j >= 0} (-1)^j x^{j (3j +- 1) / 2} なので、
// 五角数の所だけ 1 か -1 の列の逆元 (fps::inv) を 1 回取れば p になる。
// オンラインは「大きさ j の部品が 1 種類」の多重集合なので、RelaxedEulerTransform に 1 を渡すだけ。
// 核はテンプレート引数 Conv で受け、畳み込みの共通の口 (convolve.hpp) に渡す。K は体で、
// ZMod なら法は素数。1/j を使うので、n と、オンラインでは返した項の数は法より小さいこと。
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/euler_transform.hpp"
#include "neo/base/core/poly/fps.hpp"

// p(0), ..., p(n)。n = 0 なら {1}。
template <class K, class Conv= convolve_internal::Auto> std::vector<K> partition_function(int n) {
 assert(n >= 0);
 std::vector<K> q(n + 1, K());
 q[0]= K(1);
 for (int j= 1;; ++j) {
  const long long a= 1LL * j * (3 * j - 1) / 2, b= 1LL * j * (3 * j + 1) / 2;
  if (a > n) break;
  const K s= (j & 1) ? -K(1) : K(1);
  q[a]= s;
  if (b <= n) q[b]= s;
 }
 return fps::inv<Conv>(q, n + 1);
}

namespace relaxed {
// p(0), p(1), ... を 1 つずつ返す。next() を i 回呼んでいるとき (0 始まり)、p(i) が返る。
// 多重集合の f は (0, 1, 1, ...) なので、1 回目だけ 0 を渡す。
template <class K, class Conv= convolve_internal::Auto> struct RelaxedPartitionFunction {
 K next() { return et.next(count++ ? K(1) : K()); }
 private:
 RelaxedEulerTransform<K, Conv> et;
 int count= 0;
};
}  // namespace relaxed
