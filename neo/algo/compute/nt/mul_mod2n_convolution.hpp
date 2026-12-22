#pragma once
// Z/2^n Z の乗法モノイドの上の畳み込み: c_k = Σ_{i j ≡ k (mod 2^n)} a_i b_j (0 <= k < 2^n)。
// 添字 i を 2^s u (u は奇数) の段 s に分ける。奇数の側は mod 2^{n-s} で ±u (u = 1 mod 4) に折れて、
// u = 5^k が位数 2^{n-s-2} の巡回群になるので、段ごとに (符号, 5 の離散対数) の 2 次元の DFT で積を点ごとに取れる。
// 段 i1 と i2 の積は段 min(n, i1 + i2) に落ちる。段 i1 の変換 (DIF のビット反転の並び) の先頭 2^{n-2-i} 語は
// 「mod 2^{n-i} に折った入力の変換」になっているので、変換は段ごとに 1 回で済む。
// 段 s <= n-2 の変換の長さは 2^{n-2-s}、段 n-1 (2^{n-1}) と段 n (0) は長さ 1 で、変換しない。
// 変換の口を持つ核 (ntt.hpp など) を include していれば、その変換と積で回す (ByKernel)。そうでなければ、ここに書いた基数 2 の変換で回し、根は法 p の原始根から作る。
// どちらも、p は素数で、2^{n-2} | p - 1 が要る。K は ZMod (法は定数でも実行時でもよい)。O(n 2^n) 時間、O(2^n) 領域。
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <vector>
#include "neo/algo/compute/nt/primitive_root.hpp"
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/util/alloc.hpp"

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

// 核の変換で回す道。段 s の長さは l = 2^{n-2-s} で、符号の側は先に和と差にしておき、和の l 個と差の l 個を続けて置く (段 s は 2^n - 2^{n-s} 番目から)。
// 結果の段の長さが 16 以上なら、段の組ごとに変換の先頭どうしを掛けて足す。それより短い段は、長さ 8 以下に折った列の素朴な巡回の積で求める。
template <class Kern, class K> struct ByKernel {
 using Buffer= std::vector<K, alloc_internal::AllocNoInit<K>>;
 int n;
 std::vector<unsigned> pw;  // 5^e mod 2^n (e < 2^{n-2})
 explicit ByKernel(int n): n(n), pw(std::size_t(1) << (n - 2)) {
  pw[0]= 1;
  for (std::size_t e= 1; e < pw.size(); ++e) pw[e]= pw[e - 1] * 5 & ((1u << n) - 1);
 }
 K* at(Buffer& v, int s) const { return v.data() + ((std::size_t(1) << n) - (std::size_t(1) << (n - s))); }
 int length(int s) const { return 1 << (n - 2 - s); }
 // 段 s の変換と、長さ 8 (段が短ければその長さ) に折った列。段 n - 1 と n は値 1 つだけで、和の側に置く。
 struct Side {
  Buffer v;
  std::vector<K> low;
 };
 Side load(const std::vector<K>& a) const {
  Side r{Buffer(std::size_t(1) << n), std::vector<K>(16 * (n + 1))};
  for (int s= 0; s <= n - 2; ++s) {
   const int l= length(s);
   const unsigned m= 1u << (n - s);
   K *p= at(r.v, s), *q= p + l, *f= &r.low[16 * s];
   for (int e= 0; e < l; ++e) {
    const unsigned u= pw[e] & (m - 1);
    const K x= a[std::size_t(u) << s], y= a[std::size_t(m - u) << s];
    p[e]= x + y, q[e]= x - y;
   }
   for (int e= 0; e < l; ++e) f[e & 7]+= p[e], f[8 + (e & 7)]+= q[e];
   if (l >= 16) Kern::forward(p, l), Kern::forward(q, l);
  }
  r.low[16 * (n - 1)]= a[std::size_t(1) << (n - 1)], r.low[16 * n]= a[0];
  return r;
 }
 std::vector<K> run(const std::vector<K>& a, const std::vector<K>& b) const {
  Side x= load(a), y= load(b);
  Buffer v(std::size_t(1) << n);
  std::vector<K> c(std::size_t(1) << n);
  const auto half= K(2).inv().fixed();
  for (int s= 0; s <= n - 2; ++s) {
   const int l= length(s);
   K *p= at(v, s), *q= p + l;
   if (l >= 16) {
    for (int j : {0, l}) {
     for (int i= 0; i <= s; ++i) {
      const K *f= at(x.v, i) + (j ? length(i) : 0), *g= at(y.v, s - i) + (j ? length(s - i) : 0);
      if (i == 0) Kern::mul(p + j, f, g, l);
      else Kern::template mul<true>(p + j, f, g, l);
     }
     Kern::inverse(p + j, l);
    }
   } else {
    std::fill(p, p + 2 * l, K());
    for (int i= 0; i <= s; ++i)
     for (int j= 0; j < 2; ++j)
      for (int e= 0; e < 8; ++e)
       for (int g= 0; g < 8; ++g) p[j * l + ((e + g) & (l - 1))]+= x.low[16 * i + 8 * j + e] * y.low[16 * (s - i) + 8 * j + g];
   }
   const unsigned m= 1u << (n - s);
   for (int e= 0; e < l; ++e) {
    const unsigned u= pw[e] & (m - 1);
    const K z= p[e] * half, w= q[e] * half;
    c[std::size_t(u) << s]= z + w, c[std::size_t(m - u) << s]= z - w;
   }
  }
  // 段 n - 1 (2^{n-1}) と段 n (0) は、段ごとの和だけで決まる。
  std::vector<K> f(n + 1), g(n + 1);
  for (int s= 0; s <= n; ++s)
   for (int e= 0; e < 8; ++e) f[s]+= x.low[16 * s + e], g[s]+= y.low[16 * s + e];
  for (int i= 0; i <= n; ++i)
   for (int j= n - 1 - i; j <= n; ++j)
    if (j >= 0) c[i + j == n - 1 ? std::size_t(1) << (n - 1) : 0]+= f[i] * g[j];
  return c;
 }
};
// K の既定の核が include されているか。
template <class K> constexpr bool has_kernel_v= requires(const K* p) { default_kernel(p); };
template <class Conv, class K> constexpr bool by_kernel() {
 if constexpr (!std::is_same_v<Conv, convolve_internal::Auto> || has_kernel_v<K>) return convolve_internal::has_transform<kernel_t<Conv, K>, K>;
 else return false;
}
}  // namespace mul_mod2n_internal

// Conv は畳み込みの核。省くと K の既定の核で、変換の口を持つ核を include していれば、その変換で回す。
template <class K, class Conv= convolve_internal::Auto> std::vector<K> mul_mod2n_convolution(int n, const std::vector<K>& a, const std::vector<K>& b) {
 using namespace mul_mod2n_internal;
 static_assert(is_zmod_v<K>, "乗法モノイドの畳み込みは ZMod の係数だけ");
 assert(n >= 0 && n <= 30);
 const std::size_t size= std::size_t(1) << n;
 assert(a.size() == size && b.size() == size);
 if constexpr (by_kernel<Conv, K>())
  if (n >= 5 && (K::mod() - 1) % (1u << (n - 2)) == 0) return ByKernel<kernel_t<Conv, K>, K>(n).run(a, b);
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
