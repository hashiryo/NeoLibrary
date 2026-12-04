#pragma once
// Z/2^n Z の乗法モノイドの上の畳み込み: c_k = Σ_{i j ≡ k (mod 2^n)} a_i b_j (0 <= k < 2^n)。
// 添字 i を 2^s u (u は奇数) の段 s に分ける。奇数の側は mod 2^{n-s} で ±u (u = 1 mod 4) に折れて、
// u = 5^k が位数 2^{n-s-2} の巡回群になるので、段ごとに (符号, 5 の離散対数) の 2 次元の DFT で積を点ごとに取れる。
// 段 i1 と i2 の積は段 min(n, i1 + i2) に落ちる。段 i1 の変換 (DIF のビット反転の並び) の先頭 2^{n-2-i} 語は
// 「mod 2^{n-i} に折った入力の変換」になっているので、変換は段ごとに 1 回で済む。
// 段 s <= n-2 の変換の長さは 2^{n-2-s}、段 n-1 (2^{n-1}) と段 n (0) は長さ 1 で、変換しない。
// 変換の根は法 p の原始根から作る (p は素数で、2^{n-2} | p - 1 が要る)。
// K は ZMod (法は定数でも実行時でもよい)。O(n 2^n) 時間、O(2^n) 領域。
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/algo/compute/nt/primitive_root.hpp"
#include "neo/base/core/algebra/ZMod.hpp"

namespace mul_mod2n_internal {
// 長さ n = 2^k の DIF の DFT。出力の位置 p は周波数 rev(p) (k ビットのビット反転)。
// w は位数 n の原始根で、段ごとに 2 乗して位数を半分にしていく。
template <class K> void dft(K* a, int n, K w) {
 for (int len= n; len >= 2; len>>= 1) {
  const int half= len>> 1;
  for (int i= 0; i < n; i+= len) {
   K x= K(1);
   for (int j= 0; j < half; ++j) {
    const K u= a[i + j], v= a[i + j + half];
    a[i + j]= u + v;
    a[i + j + half]= (u - v) * x;
    x*= w;
   }
  }
  w*= w;
 }
}
// dft の逆。DIT で、最後に 1/n を掛ける。段の根は w^{-n/len} で、len が倍になるごとに指数が半分になる。
template <class K> void idft(K* a, int n, K w) {
 const K iw= w.inv();
 for (int len= 2; len <= n; len<<= 1) {
  K r= iw;
  for (int e= n / len; e > 1; e>>= 1) r*= r;
  const int half= len>> 1;
  for (int i= 0; i < n; i+= len) {
   K x= K(1);
   for (int j= 0; j < half; ++j) {
    const K u= a[i + j], v= a[i + j + half] * x;
    a[i + j]= u + v;
    a[i + j + half]= u - v;
    x*= r;
   }
  }
 }
 const K iv= K(n).inv();
 for (int i= 0; i < n; ++i) a[i]*= iv;
}
}  // namespace mul_mod2n_internal

template <class K> std::vector<K> mul_mod2n_convolution(int n, const std::vector<K>& a, const std::vector<K>& b) {
 using namespace mul_mod2n_internal;
 static_assert(is_zmod_v<K>, "乗法モノイドの畳み込みは ZMod の係数だけ");
 assert(n >= 0 && n <= 30);
 const std::size_t size= std::size_t(1) << n;
 assert(a.size() == size && b.size() == size);
 std::vector<K> res(size, K());
 if (n == 0) {
  res[0]= a[0] * b[0];
  return res;
 }
 const std::size_t mask= size - 1;
 // 段 i の長さ: max(1, 2^{n - 2 - i})。
 const auto asize= [n](int i) { return std::size_t(1) << std::max(0, n - 2 - i); };
 // pow5[j][k] = (-1)^j 5^k mod 2^n (k < 2^{n-2}、n < 2 のときは 1 個)。
 const int hn= n >= 2 ? (1 << (n - 2)) : 1;
 std::vector<std::size_t> pow5[2];
 pow5[0].resize(hn), pow5[1].resize(hn);
 pow5[0][0]= 1;
 for (int k= 1; k < hn; ++k) pow5[0][k]= (pow5[0][k - 1] * 5) & mask;
 for (int k= 0; k < hn; ++k) pow5[1][k]= (-pow5[0][k]) & mask;
 // 各段の (符号, 5 の離散対数) の配列。段 n-1 (2^{n-1}) と段 n (0) は奇数部が 1。
 std::vector<std::vector<K>> A(2 * (n + 1)), B(2 * (n + 1)), C(2 * (n + 1));
 for (int i= 0; i <= n; ++i) {
  const std::size_t sz= asize(i);
  for (int j= 0; j < 2; ++j) A[2 * i + j].resize(sz), B[2 * i + j].resize(sz), C[2 * i + j].assign(sz, K());
 }
 for (int i= 0; i <= n - 2; ++i)
  for (int j= 0; j < 2; ++j)
   for (std::size_t k= 0; k < asize(i); ++k) {
    const std::size_t idx= (pow5[j][k] << i) & mask;
    A[2 * i + j][k]= a[idx], B[2 * i + j][k]= b[idx];
   }
 A[2 * (n - 1)][0]= a[std::size_t(1) << (n - 1)], B[2 * (n - 1)][0]= b[std::size_t(1) << (n - 1)];
 A[2 * n][0]= a[0], B[2 * n][0]= b[0];
 // 変換の根 (段 0 の長さ 2^{n-2} の原始根)。n < 3 では変換が無い。
 const bool trans= n >= 3;
 K w= K(1);
 if (trans) {
  const unsigned long long p= K::mod();
  assert((p - 1) % (1ull << (n - 2)) == 0);
  w= K::raw((unsigned)primitive_root(p)).pow((p - 1) >> (n - 2));
 }
 // 順: 段 0..n-2 を (5 の離散対数の DFT) → (符号の実 DFT) の順に変換する。
 for (int i= 0; i <= n - 2; ++i) {
  const std::size_t sz= asize(i);
  if (trans && sz >= 2)
   for (int j= 0; j < 2; ++j) dft(A[2 * i + j].data(), int(sz), w), dft(B[2 * i + j].data(), int(sz), w);
  for (std::size_t k= 0; k < sz; ++k) {
   const K x0= A[2 * i][k], x1= A[2 * i + 1][k];
   A[2 * i][k]= x0 + x1, A[2 * i + 1][k]= x0 - x1;
   const K y0= B[2 * i][k], y1= B[2 * i + 1][k];
   B[2 * i][k]= y0 + y1, B[2 * i + 1][k]= y0 - y1;
  }
  w*= w;
 }
 // 段の組 (i1, i2) の積を段 min(n, i1 + i2) に足す。変換の先頭ほど短い段の変換になっている。
 for (int i1= 0; i1 <= n; ++i1)
  for (int i2= 0; i2 <= n; ++i2) {
   const int i= std::min(n, i1 + i2);
   const std::size_t sz= asize(i);
   for (int j= 0; j < 2; ++j)
    for (std::size_t k= 0; k < sz; ++k) C[2 * i + j][k]+= A[2 * i1 + j][k] * B[2 * i2 + j][k];
  }
 // 逆: DFT を戻してから符号を戻す。
 if (trans) {
  const unsigned long long p= K::mod();
  w= K::raw((unsigned)primitive_root(p)).pow((p - 1) >> (n - 2));
  for (int i= 0; i <= n - 2; ++i) {
   const std::size_t sz= asize(i);
   if (sz >= 2)
    for (int j= 0; j < 2; ++j) idft(C[2 * i + j].data(), int(sz), w);
   w*= w;
  }
 }
 // 符号の逆は 1/2 (DFT の逆は idft が 1/長さ を掛ける)。
 const K iv2= K(2).inv();
 for (int i= n - 2; i >= 0; --i) {
  const std::size_t sz= asize(i);
  for (std::size_t k= 0; k < sz; ++k) {
   const K x0= C[2 * i][k], x1= C[2 * i + 1][k];
   C[2 * i][k]= (x0 + x1) * iv2, C[2 * i + 1][k]= (x0 - x1) * iv2;
  }
 }
 for (int i= 0; i <= n - 2; ++i)
  for (int j= 0; j < 2; ++j)
   for (std::size_t k= 0; k < asize(i); ++k) res[(pow5[j][k] << i) & mask]= C[2 * i + j][k];
 res[std::size_t(1) << (n - 1)]= C[2 * (n - 1)][0];
 res[0]= C[2 * n][0];
 return res;
}
