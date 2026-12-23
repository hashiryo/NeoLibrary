#pragma once
#include <cassert>
#include <vector>
#include "neo/algo/compute/nt/primitive_root.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/util/alloc.hpp"
// Z/pZ (p は素数) の乗法モノイドの上の畳み込み: c_k = Σ_{i j ≡ k (mod p)} a_i b_j (0 <= k < p)。a, b は長さ p。
// 0 でない添字は原始根 g の冪で 1 周するので、i = g^x と置くと長さ p - 1 の巡回の畳み込みになる。線形の積を 1 回作って
// x^{p-1} - 1 で折る。c_0 は i = 0 か j = 0 の組の和で、a_0 Σb + (Σa - a_0) b_0。
// g の冪の表は Shoup の掛け算で作る。g^{x + (p-1)/2} = -g^x なので、表は前の半分だけを持つ。
// Conv は畳み込みの核。省くと K の既定の核を使う。時間は長さ p - 1 どうしの畳み込み 1 回と O(p)。

// p は素数で、a.size() = b.size() = p。
template <class K, class Conv= convolve_internal::Auto> std::vector<K> mul_modp_convolution(int p, const std::vector<K>& a, const std::vector<K>& b) {
 assert(p >= 2 && int(a.size()) == p && int(b.size()) == p);
 std::vector<K> c(p, K());
 K sa= K(), sb= K();
 for(const K& x: a) sa+= x;
 for(const K& x: b) sb+= x;
 c[0]= a[0] * sb + (sa - a[0]) * b[0];
 const int n= p - 1, h= n / 2;
 if(n == 1) return c[1]= a[1] * b[1], c;
 std::vector<int> pw(h);  // g^x (0 <= x < h)
 {
  const unsigned g= unsigned(primitive_root(p)), m= unsigned(p);
  const unsigned long long q= ((unsigned long long)g << 32) / m;
  unsigned x= 1;
  for(int k= 0; k < h; ++k) {
   pw[k]= int(x);
   const unsigned r= x * g - unsigned((x * q) >> 32) * m;  // [0, 2m)
   x= r >= m ? r - m : r;
  }
 }
 std::vector<K, alloc_internal::AllocNoInit<K>> u(n), v(n), w(2 * n);
 for(int k= 0; k < h; ++k) {
  const int i= pw[k], j= p - i;
  u[k]= a[i], u[k + h]= a[j], v[k]= b[i], v[k + h]= b[j];
 }
 convolve_range<Conv>(u.data(), n, v.data(), n, 0, 2 * n, w.data());
 for(int k= 0; k < h; ++k) {
  const int i= pw[k], j= p - i;
  c[i]= w[k] + w[k + n], c[j]= w[k + h] + w[k + h + n];
 }
 return c;
}
