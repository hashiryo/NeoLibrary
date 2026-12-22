#pragma once
// 巡回の多変数畳み込み (mod x_k^{n_k} - 1)。
//   multivariate_convolve_cyclic<Conv>(ns, roots, f, g): f と g は ∏ n_k 個の配列で、i = i_0 + i_1 n_0 + i_2 n_0 n_1 + ... の位置が (x_0^{i_0}, x_1^{i_1}, ...) の係数。
// roots[k] は 1 の原始 n_k 乗根 (n_k 乗して初めて 1 になる元) で、呼ぶ側が渡す。K は体で、法が素数の ZMod なら n_k が 法 - 1 を割るときに取れる。ZMod<0> も使える。
// 長さが SHORT 以下の軸は、定義どおりの DFT を取る。ZMod なら 8 本の線を同時に回す。
// それより長い軸は、互いに素な長さのものを中国剰余定理で 1 本の巡回にまとめ、DFT を取った軸の点ごとに、核の線形の畳み込みを折り返して掛ける。まとめられなかった長い軸だけは、chirp-z で評価する。
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <numeric>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/geometric.hpp"
#include "neo/base/core/util/simd.hpp"

namespace multivariate_cyclic_internal {
using std::size_t;
constexpr int SHORT= 16;
// a を長さ st len の塊に切り、塊ごとに、st おきの len 個の DFT を st 本取る。r は 1 の原始 len 乗根。
template <class K> void dft(K* a, size_t n, size_t st, int len, K r) {
 std::vector<K> w(size_t(len) * len), x(len);  // w[len j + i] = r^{ij}
 K u= K(1);
 for (int j= 0; j < len; ++j, u*= r) {
  K v= K(1);
  for (int i= 0; i < len; ++i, v*= u) w[size_t(len) * j + i]= v;
 }
 if constexpr (is_zmod_v<K>)
  if (st >= 8 && len > 1) {  // 法は、1 の原始 len 乗根 (len > 1) があるので奇数の素数
   using u32= unsigned;
   using u64= unsigned long long;
   const u32 M= K::mod(), R= u32((u64(1) << 32) % M);
   u32 ni= M;
   for (int i= 0; i < 5; ++i) ni*= 2 - M * ni;
   const auto splat= [](u32 v) { return _mm256_set1_epi32(int(v)); };
   const __m256i m1= splat(M), m2= splat(2 * M), niv= splat(0u - ni), rv= splat(R), low= _mm256_set1_epi64x(0xffffffff);
   const auto fold= [&](__m256i s) { return _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(s, 32), rv), _mm256_and_si256(s, low)); };
   const auto redc= [&](__m256i s) { return _mm256_add_epi64(s, _mm256_mul_epu32(_mm256_mul_epu32(s, niv), m1)); };
   const auto cut= [](__m256i v, __m256i m) { return _mm256_min_epu32(v, _mm256_sub_epi32(v, m)); };
   __m256i c[SHORT * SHORT];
   for (size_t i= 0; i < w.size(); ++i) c[i]= splat((w[i] * K(R)).val());  // Montgomery の表現
   __m256i e[SHORT], o[SHORT];
   K tail[8 * SHORT];
   for (size_t b= 0; b < n; b+= st * len)
    for (size_t t= 0; t < st; t+= 8) {
     K* p= a + b + t;
     size_t s= st;
     const int cnt= int(std::min<size_t>(8, st - t));
     if (cnt < 8) {  // 端の線は、8 本ぶんの置き場に写してから回す
      for (int i= 0; i < len; ++i) std::fill(std::copy_n(p + st * i, cnt, tail + 8 * i), tail + 8 * i + 8, K());
      p= tail, s= 8;
     }
     for (int i= 0; i < len; ++i) e[i]= cut(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(p + s * i)), m1), o[i]= _mm256_srli_epi64(e[i], 32);
     for (int j= 0; j < len; ++j) {
      const __m256i* q= c + len * j;
      __m256i y= _mm256_setzero_si256(), z= y;
      for (int i= 0; i < len; ++i) {
       if (i == 8) y= fold(y), z= fold(z);  // 積は 2^60 未満なので、8 個ずつなら溢れない
       y= _mm256_add_epi64(y, _mm256_mul_epu32(e[i], q[i])), z= _mm256_add_epi64(z, _mm256_mul_epu32(o[i], q[i]));
      }
      y= _mm256_blend_epi32(_mm256_srli_epi64(redc(y), 32), redc(z), 0xAA);
      _mm256_storeu_si256(reinterpret_cast<__m256i*>(p + s * j), cut(cut(y, m2), m1));
     }
     if (cnt < 8)
      for (int i= 0; i < len; ++i) std::copy_n(tail + 8 * i, cnt, a + b + t + st * i);
    }
   return;
  }
 for (size_t b= 0; b < n; b+= st * len)
  for (size_t t= 0; t < st; ++t) {
   K* p= a + b + t;
   for (int i= 0; i < len; ++i) x[i]= p[st * i];
   for (int j= 0; j < len; ++j) {
    K s= x[0];
    for (int i= 1; i < len; ++i) s+= x[i] * w[size_t(len) * j + i];
    p[st * j]= s;
   }
  }
}
// 軸の分け方。
struct Plan {
 std::vector<size_t> st;            // 軸の刻み
 std::vector<int> dft, chirp, conv;  // DFT を取る短い軸、chirp-z の長い軸、1 本にまとめて畳み込む長い軸
 size_t n= 1, head= 1;              // head: 刻みが 8 未満の短い軸を含む、いちばん短い先頭の塊
 explicit Plan(const std::vector<int>& ns) {
  std::vector<int> ord(ns.size());
  for (int k= 0; k < int(ns.size()); ++k) st.push_back(n), n*= size_t(ns[k]), ord[k]= k;
  std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return ns[a] > ns[b]; });
  long long d= 1;
  for (int k : ord) {
   if (ns[k] <= SHORT) {
    if (ns[k] > 1) dft.push_back(k), head= st[k] < 8 ? std::max(head, st[k] * ns[k]) : head;
   } else if (std::gcd(d, (long long)ns[k]) == 1) conv.push_back(k), d*= ns[k];
   else chirp.push_back(k);
  }
 }
};
// dft と chirp の軸を、roots の根で評価する。
template <class Conv, class K> void transform(std::vector<K>& a, const std::vector<int>& ns, const std::vector<K>& roots, const Plan& p) {
 const size_t m= p.n / p.head;
 const bool turn= p.head > 1 && m >= 8;
 for (int k : p.dft)
  if (!turn || p.st[k] >= p.head) dft(a.data(), p.n, p.st[k], ns[k], roots[k]);
 if (turn) {  // 刻みの短い軸は、先頭の塊と残りを入れ替えて並べ、刻みを m 倍にしてから回す
  std::vector<K> b(p.n);
  for (size_t i= 0; i < m; ++i)
   for (size_t j= 0; j < p.head; ++j) b[m * j + i]= a[p.head * i + j];
  for (int k : p.dft)
   if (p.st[k] < p.head) dft(b.data(), p.n, p.st[k] * m, ns[k], roots[k]);
  for (size_t i= 0; i < m; ++i)
   for (size_t j= 0; j < p.head; ++j) a[p.head * i + j]= b[m * j + i];
 }
 for (int k : p.chirp) {
  const size_t st= p.st[k];
  std::vector<K> x(ns[k]);
  for (size_t b= 0; b < p.n; b+= st * ns[k])
   for (size_t t= b; t < b + st; ++t) {
    for (int i= 0; i < ns[k]; ++i) x[i]= a[t + st * i];
    const std::vector<K> y= multipoint_eval_geometric<Conv>(x, K(1), roots[k], ns[k]);
    for (int i= 0; i < ns[k]; ++i) a[t + st * i]= y[i];
   }
 }
}
}  // namespace multivariate_cyclic_internal

template <class Conv= convolve_internal::Auto, class K>
std::vector<K> multivariate_convolve_cyclic(const std::vector<int>& ns, const std::vector<K>& roots, std::vector<K> f, std::vector<K> g) {
 using namespace multivariate_cyclic_internal;
 const Plan p(ns);
 assert(roots.size() == ns.size() && f.size() == p.n && g.size() == p.n);
 transform<Conv>(f, ns, roots, p), transform<Conv>(g, ns, roots, p);
 if (p.conv.empty())
  for (size_t i= 0; i < p.n; ++i) f[i]*= g[i];
 else {
  // at[i] は、まとめた 1 本の i 番目の位置。base は、その 1 本ずつの先頭。
  int d= 1;
  for (int k : p.conv) d*= ns[k];
  std::vector<size_t> at(d), base{0};
  for (int k : p.conv)
   for (int i= 0; i < d; ++i) at[i]+= p.st[k] * (i % ns[k]);
  for (int k= 0; k < int(ns.size()); ++k)
   if (std::find(p.conv.begin(), p.conv.end(), k) == p.conv.end())
    for (size_t i= 0, m= base.size(); i < m * (ns[k] - 1); ++i) base.push_back(base[i] + p.st[k]);
  std::vector<K> a(d), b(d), c(2 * d - 1);
  for (size_t s : base) {
   for (int i= 0; i < d; ++i) a[i]= f[s + at[i]], b[i]= g[s + at[i]];
   convolve_range<Conv>(a.data(), d, b.data(), d, 0, 2 * d - 1, c.data());
   for (int i= 0; i < d; ++i) f[s + at[i]]= i < d - 1 ? c[i] + c[i + d] : c[i];
  }
 }
 // 逆: 根を逆数に替えて評価し、評価した軸の長さで割る。
 std::vector<K> inv(roots);
 K scale= K(1);
 for (const auto* v : {&p.dft, &p.chirp})
  for (int k : *v) inv[k]= K(1) / roots[k], scale*= K(ns[k]);
 transform<Conv>(f, ns, inv, p);
 if (!(scale == K(1))) {
  scale= K(1) / scale;
  for (K& x : f) x*= scale;
 }
 return f;
}
