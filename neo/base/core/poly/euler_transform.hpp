#pragma once
// オイラー変換 (Euler transform、MSET ともいう)。f から
//   g = exp( Σ_{k>=1} f(x^k) / k )
// を作る。f[0] = 0 が要る。g は「大きさ j の部品が f_j 種類あり、それを何個でも選ぶ」多重集合の母関数で、
// g = Π_j (1 - x^j)^{-f_j} と同じ。h_j = (Σ_{d|j} d f_d) / j として g = exp(h)。
//   euler_transform<Conv>(f, n): f の先頭 n 項から g の先頭 n 項を作る (オフライン)。O(M(n))。
//   relaxed::RelaxedEulerTransform<K, Conv>: f の係数を 1 つずつ受けて、g の係数を次数の順に返す (オンライン)。
//     next(f_i) が g の i 次の係数を返す。O(n log^2 n)。
// どちらも核はテンプレート引数 Conv で受け、畳み込みの共通の口 (convolve.hpp) に渡す。K は体で、
// ZMod なら法は素数。1/j を使うので、n と、オンラインでは next を呼んだ回数は法より小さいこと。
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/fps.hpp"
#include "neo/base/core/poly/relaxed.hpp"

namespace euler_transform_internal {
// 1!、2!、... の列と、その 1 回の逆元から 1/k (k = 1..n) を作る。
template <class K> std::vector<K> inverse_table(int n) {
 std::vector<K> inv(n + 1, K()), pre(n + 1, K(1));
 for (int k= 1; k <= n; ++k) pre[k]= pre[k - 1] * K(k);
 K t= pre[n].inv();
 for (int k= n; k >= 1; --k) inv[k]= t * pre[k - 1], t*= K(k);
 return inv;
}
}  // namespace euler_transform_internal

// f の先頭 n 項から MSET(f) の先頭 n 項。f[0] = 0 が要る。O(M(n))。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> euler_transform(const std::vector<K>& f, int n) {
 assert(n >= 0);
 assert(f.empty() || f[0] == K());
 std::vector<K> g(n, K());
 if (n == 0) return g;
 // D[j] = Σ_{d | j} d f_d を、d から倍数へ配る。
 const int len= std::min<int>(f.size(), n);
 for (int d= 1; d < len; ++d) {
  const K v= f[d] * K(d);
  for (int j= d; j < n; j+= d) g[j]+= v;
 }
 // h[j] = D[j] / j にしてから exp。
 const std::vector<K> inv= euler_transform_internal::inverse_table<K>(n - 1);
 for (int j= 1; j < n; ++j) g[j]*= inv[j];
 return fps::exp<Conv>(g, n);
}

namespace relaxed {
// f の係数を 1 つずつ受け取り、MSET(f) の係数を次数の順に返す。f[0] = 0 が要る。
// next を i 回呼んでいるとき (0 始まりで i 番目を渡すとき)、g の i 次の係数が返る。O(n log^2 n)。
// g' = h' g から i g_i = Σ_{k<i} (k+1) h_{k+1} g_{i-1-k} なので、オフライン側を A_k = (k+1) h_{k+1} = Σ_{d|k+1} d f_d
// にした両方オンラインの畳み込み 1 本で係数を決めていける。A は f の約数の和なので、k+1 が 2 の冪になるたびに
// 次の区間の倍数へ配って持つ (足す回数の合計は O(n log n))。1/j は 2 の冪の区間ごとにまとめて作る。
template <class K, class Conv= convolve_internal::Auto> struct RelaxedEulerTransform {
 // f の次の係数を受け取り、MSET(f) のその次数の係数を返す。
 K next(K f_i) {
  const int i= int(f.size());
  f.push_back(f_i);
  if (i == 0) {
   assert(f[0] == K());
   out.push_back(K(1));
   return out[0];
  }
  extend(i);
  // A_{i-1} = i h_i = Σ_{d | i} d f_d。cache が k >= 2 の分、i f_i が k = 1 の分。
  const K a= cache[i] + K(i) * f[i];
  // 返り値は (A * g)_{i-1} = i g_i。
  out.push_back(cv.next(a, out[i - 1]) * inv[i]);
  return out[i];
 }
 private:
 // i が 2 の冪なら、cache を [i, 2i) まで広げ、答えの列 (A の倍数への配り) と 1/j の表を次の区間まで作る。
 void extend(int i) {
  if (i & (i - 1)) return;
  cache.resize(2 * i, K());
  for (int d= 1; d < i; ++d) {
   const K v= f[d] * K(d);
   if (v == K()) continue;
   for (int k= (i + d - 1) / d, ed= (2 * i + d - 1) / d; k < ed; ++k) cache[d * k]+= v;
  }
  // inv[i..2i) を 1 回の逆元で作る。法 p のとき区間が p をまたぐと K(p) = 0 になるので、
  // 0 になる手前 (l + len = p) で止める。next を p 回より少なく呼ぶ前提では、使う i は p - 2 以下なので足りる。
  const int l= i;
  inv.resize(2 * l, K());
  std::vector<K> pre(l, K(1));
  int len= 0;
  while (len < l && K(l + len) != K()) {
   pre[len]= (len ? pre[len - 1] : K(1)) * K(l + len);
   ++len;
  }
  if (len) {
   K t= pre[len - 1].inv();
   for (int s= l + len - 1; s >= l; --s) inv[s]= t * (s == l ? K(1) : pre[s - l - 1]), t*= K(s);
  }
 }
 std::vector<K> f;      // 受け取った f の係数
 std::vector<K> cache;  // Σ_{d | j, d < j} d f_d を j ごとに (2 の冪の区間で作る)
 std::vector<K> inv;    // 1/j (2 の冪の区間で作る)
 std::vector<K> out;    // 返した g の係数
 Convolution<K, Conv> cv;  // A と g の畳み込み
};
}  // namespace relaxed
