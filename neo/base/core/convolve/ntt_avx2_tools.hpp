#pragma once
// AVX2 の小道具。NTT の核 (ntt_avx2_impl.hpp)、核に足す変換 (ntt_double.hpp、ntt_tree.hpp、ntt_graeffe.hpp)、要素ごとの計算 (elementwise.hpp)、多変数の畳み込み (multivariate.hpp) が使う。
// 掛け算は Montgomery (R = 2^32) で、8 レーンを mul_epu32 の 2 本に分けて掛け、blend で戻す。
#include <algorithm>
#include <cstdint>
#include <vector>
#include "neo/base/core/convolve/ntt_common.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/core/util/simd.hpp"

#ifndef __x86_64__
#define NEO_NTT_SIMDE 1
#endif

namespace neo_ntt_avx2_internal {
using u32= unsigned;
using u64= unsigned long long;
using V= __m256i;

// 積を足し込んでいく途中の和に、1 項足すたびに呼ぶ。中身は空で、GCC に足し算の順を組み替えさせない。
// 組み替えられると、先に積を全部作ってから足す順になり、途中の値がレジスタに収まらずメモリに溢れる (葉の積で 2 割ほど遅くなる)。
[[gnu::always_inline]] inline void keep_order([[maybe_unused]] V& sum) {
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
 asm("" : "+x"(sum));
#endif
}

// 作業の配列。確保は util/alloc.hpp に任せ、64 byte にそろえ、1 MB 以上は 2 MB 境界に置いて huge page を頼む。
// 最初の呼び出しで触るので、4 KB のページのままだと、長さ 2^20 の畳み込み 1 回でページの割り当てが 2 割ほどを占める。
struct abuf {
 u32* p= nullptr;
 int n= 0;
 abuf()= default;
 abuf(const abuf&)= delete;
 abuf& operator=(const abuf&)= delete;
 ~abuf() { drop(); }
 // 長さを n_ にして先頭を返す。すでにその長さなら何もしない (中身はそのまま)。長さが変わると中身は不定になる。
 u32* assign(int n_) {
  if (n == n_) return p;
  drop();
  p= alloc_internal::AllocNoInit<u32>().allocate(n_), n= n_;
  return p;
 }
private:
 void drop() {
  if (p) alloc_internal::AllocNoInit<u32>().deallocate(p, n);
 }
};

// ひねりの表の置き場。表は作ったら最後まで残すので、まとめて取った領域から順に切り出す (64 byte 境界、中身は不定)。
// 最初は 64 KB で、足りなくなったら 2 MB (それより大きい表はその大きさ) ずつ足し、huge page に載せる。
inline u32* table_alloc(int n) {
 using Block= std::vector<u32, alloc_internal::AllocNoInit<u32>>;
 static thread_local std::vector<Block> blocks;
 static thread_local u32* cur= nullptr;
 static thread_local int left= 0;
 n= (n + 15) & ~15;
 u32* p= cur;
 if (left < n) {
  const int cap= std::max(n, blocks.empty() ? 1 << 14 : 1 << 19);
  p= blocks.emplace_back(cap).data();
  if (cap - n <= left) return p;  // 前の領域の残りのほうが広いので、そちらを使い続ける
  left= cap;
 }
 cur= p + n, left-= n;
 return p;
}

// n は奇数。n^{-1} mod 2^32。
constexpr u32 inv_mod2_32(u32 n) {
 u32 x= 1;
 for (int i= 0; i < 5; ++i) x*= 2 - n * x;
 return x;
}
template <unsigned P> constexpr u32 pow2_32_mod() {
 u64 r= 1;
 for (int i= 0; i < 32; ++i) r= r * 2 % P;
 return u32(r);
}

template <unsigned P> struct mc {
 static constexpr u32 p= P, p2= 2 * P;
 static constexpr u32 ni= u32(0) - inv_mod2_32(P);  // -P^{-1} mod 2^32
 static constexpr u32 r= pow2_32_mod<P>();          // 2^32 mod P
 static constexpr u32 r2= u32(u64(r) * r % P);      // 2^64 mod P
};

template <unsigned P> u32 spow(u32 a, u64 e) {  // ふつうの値のべき (a < P)
 u64 r= 1, b= a;
 for (; e; e>>= 1, b= b * b % P)
  if (e & 1) r= r * b % P;
 return u32(r);
}

// 原始根 (ふつうの値)。ntt.hpp の primitive_root を使い回す。
template <unsigned P> u32 groot() {
 static const u32 g= ntt_internal::primitive_root<P>().val();
 return g;
}

// Montgomery の掛け算 (スカラー)。a < 4P、b < P で、結果は P 未満。
template <unsigned P> constexpr u32 smul(u32 a, u32 b) {
 constexpr u32 ni= mc<P>::ni;
 u64 x= u64(a) * b;
 u64 z= (x + u64(u32(x) * ni) * P) >> 32;
 return u32(z >= P ? z - P : z);
}
// ふつうの値を Montgomery に直す (a < P でなくてもよい。a < 4P で結果 < P)。
template <unsigned P> u32 smont(u32 a) { return smul<P>(a, mc<P>::r2); }

template <unsigned P> V vsplat(u32 x) { return _mm256_set1_epi32(int(x)); }
template <unsigned P> V vload(const u32* p) { return _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p)); }
template <unsigned P> void vstore(u32* p, V x) { _mm256_storeu_si256(reinterpret_cast<__m256i*>(p), x); }
template <unsigned P> V vplus(V x, V y) { return _mm256_add_epi32(x, y); }
template <unsigned P> V vdiff(V x, V y) { return _mm256_sub_epi32(_mm256_add_epi32(x, vsplat<P>(mc<P>::p2)), y); }
// 4P 未満の値を 2P 未満に落とす。
template <unsigned P> V vlow(V x) { return _mm256_min_epu32(x, _mm256_sub_epi32(x, vsplat<P>(mc<P>::p2))); }
// 2P 未満の値を P 未満に落とす (表の値を正規化する)。
template <unsigned P> V vcanon(V x) { return _mm256_min_epu32(x, _mm256_sub_epi32(x, vsplat<P>(P))); }

// Montgomery の掛け算 (8 レーン)。x < 4P、w < P。結果は 2P 未満。same なら w は全レーン同じ (率や 4 乗根) で、右にずらすのが 1 つ減る。
// 積 t = x w の下位 32 bit から q = t * ni mod 2^32 を作り、t + q P の上位 32 bit を取る。
// 偶数レーンは t を右に 32 ずらし、奇数レーンは o の上位 32 bit がもともと奇数レーンにあるので混ぜる。
// 奇数レーンは x と w を右に 32 ずらしてから掛ける (ずらさないと偶数レーンの値と混ざる)。
template <unsigned P, bool same= false> V vmul(V x, V w) {
 const V pv= vsplat<P>(P), niv= vsplat<P>(mc<P>::ni);
 const V xo= _mm256_srli_epi64(x, 32), wo= same ? w : _mm256_srli_epi64(w, 32);
 const V t= _mm256_mul_epu32(x, w), to= _mm256_mul_epu32(xo, wo);
 const V qe= _mm256_mul_epu32(t, niv), qo= _mm256_mul_epu32(to, niv);
 const V e= _mm256_add_epi64(t, _mm256_mul_epu32(qe, pv));
 const V o= _mm256_add_epi64(to, _mm256_mul_epu32(qo, pv));
 return _mm256_blend_epi32(_mm256_srli_epi64(e, 32), o, 0xAA);
}

// 32 bit の下位だけの積。SIMDe の mullo_epi32 は符号つきで掛けて UBSan に鳴るので、SIMDe では符号なしの関数を呼ぶ。
template <unsigned P> V vpmulld(V a, V b) {
#ifndef NEO_NTT_SIMDE
 return _mm256_mullo_epi32(a, b);
#else
 return simde_x_mm256_mullo_epu32(a, b);
#endif
}
// 定数倍 (Shoup の方法)。w < P と、その商 q = floor(w 2^32 / P) の組。
struct factor {
 V w, q;
};
template <unsigned P> u32 shoup_q(u32 w) { return u32((u64(w) << 32) / P); }
template <unsigned P> factor splat(u32 w, u32 q) { return {vsplat<P>(w), vsplat<P>(q)}; }
template <unsigned P> factor splat(u32 w) { return splat<P>(w, shoup_q<P>(w)); }
// x c mod P。x < 2^32 で、結果は 2P 未満。lanes なら c がレーンごとに違う。
template <unsigned P, bool lanes= false> V vscale(V x, const factor& c) {
 const V e= _mm256_mul_epu32(x, c.q), o= _mm256_mul_epu32(_mm256_srli_epi64(x, 32), lanes ? _mm256_srli_epi64(c.q, 32) : c.q);
 const V q= _mm256_blend_epi32(_mm256_srli_epi64(e, 32), o, 0xAA);
 return _mm256_sub_epi32(vpmulld<P>(x, c.w), vpmulld<P>(q, vsplat<P>(P)));
}

// n^{-1} mod P。n = 2^e ごとに残す。
template <unsigned P> u32 inv_n_scalar(int n) {
 static thread_local u32 tab[26]= {};
 const int e= __builtin_ctz(unsigned(n));
 if (!tab[e]) tab[e]= spow<P>(unsigned(n), u64(P - 2));
 return tab[e];
}
// q[i] = floor(w[i] 2^32 / P)。r = w[i] 2^32 mod P とすると q[i] P = w[i] 2^32 - r なので、下位 32 bit で q[i] = r * (-P^{-1})。
template <unsigned P> void table_quot(u32* q, const u32* w, int n) {
 const V r2= vsplat<P>(mc<P>::r2), niv= vsplat<P>(mc<P>::ni);
 int i= 0;
 for (; i + 8 <= n; i+= 8) vstore<P>(q + i, vpmulld<P>(vcanon<P>(vmul<P, true>(vload<P>(w + i), r2)), niv));
 for (; i < n; ++i) q[i]= shoup_q<P>(w[i]);
}
// 変換どうしの積に掛ける倍率。積の和は R で割られて出るので、R を掛けて戻す。逆変換の段が残す m 倍も、ここで 1 / m を掛けて消す。
template <unsigned P> u32 product_scale(int m) { return u32(u64(mc<P>::r) * inv_n_scalar<P>(m) % P); }

// 8 × 8 の転置。葉を 8 個ずつ、葉 1 つを 1 レーンに置き直すのに使う。
// GCC は、頼まないとこの関数を展開しない。呼び出しのたびに 8 本ともメモリを通り、呼ぶ側のループまで、値をメモリに置いたままの計算になる。
template <unsigned P> [[gnu::always_inline]] inline void transpose8(V* r) {
 V t[8], u[8];
#pragma GCC unroll 4
 for (int i= 0; i < 8; i+= 2) t[i]= _mm256_unpacklo_epi32(r[i], r[i + 1]), t[i + 1]= _mm256_unpackhi_epi32(r[i], r[i + 1]);
#pragma GCC unroll 4
 for (int i= 0; i < 4; ++i) {
  const int j= (i & 1) | (i & 2) << 1;
  u[2 * i]= _mm256_unpacklo_epi64(t[j], t[j + 2]), u[2 * i + 1]= _mm256_unpackhi_epi64(t[j], t[j + 2]);
 }
#pragma GCC unroll 4
 for (int i= 0; i < 4; ++i) r[i]= _mm256_permute2x128_si256(u[i], u[i + 4], 0x20), r[i + 4]= _mm256_permute2x128_si256(u[i], u[i + 4], 0x31);
}
}  // namespace neo_ntt_avx2_internal
