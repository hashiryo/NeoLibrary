#pragma once
// AVX2 の核の小道具。ntt_avx2_impl.hpp と multivariate.hpp が使う。
// 値は Montgomery (R = 2^32) で持ち、8 レーンの掛け算は mul_epu32 を 2 本と blend で組む。
// ひねりの表を持つ形の掛け算 (vmult、vmults) は、商を vpmulld で作る。SIMDe の mullo は符号付きで掛けて
// UBSan に鳴るので、SIMDe のとき (x86 以外) は vmul、vmuls の道に替える。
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

// 小さい段をまとめて回すタイルの長さ (2 の冪)。4 KB から 8 KB くらい。
constexpr int dft_tile= 2048;
// 葉の積をまとめて回すタイルのベクトル数 (要素数では 8 倍)。
constexpr int tile_vec= 256;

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

template <unsigned P> u32 slow(u32 x) { return x >= mc<P>::p2 ? x - mc<P>::p2 : x; }
template <unsigned P> u32 sdiff(u32 x, u32 y) { return x + mc<P>::p2 - y; }

template <unsigned P> V vsplat(u32 x) { return _mm256_set1_epi32(int(x)); }
template <unsigned P> V vload(const u32* p) { return _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p)); }
template <unsigned P> void vstore(u32* p, V x) { _mm256_storeu_si256(reinterpret_cast<__m256i*>(p), x); }
template <unsigned P> __m128i vload128(const u32* p) { return _mm_loadu_si128(reinterpret_cast<const __m128i*>(p)); }
template <unsigned P> __m128i vsplat128(u32 x) { return _mm_set1_epi32(int(x)); }
// 128 bit を 2 本つないで 1 本の 8 レーンにする。
template <unsigned P> V vcombine128(__m128i lo, __m128i hi) { return _mm256_inserti128_si256(_mm256_castsi128_si256(lo), hi, 1); }
template <unsigned P> V vplus(V x, V y) { return _mm256_add_epi32(x, y); }
template <unsigned P> V vdiff(V x, V y) { return _mm256_sub_epi32(_mm256_add_epi32(x, vsplat<P>(mc<P>::p2)), y); }
// 4P 未満の値を 2P 未満に落とす。
template <unsigned P> V vlow(V x) { return _mm256_min_epu32(x, _mm256_sub_epi32(x, vsplat<P>(mc<P>::p2))); }
// 2P 未満の値を P 未満に落とす (表の値を正規化する)。
template <unsigned P> V vcanon(V x) { return _mm256_min_epu32(x, _mm256_sub_epi32(x, vsplat<P>(P))); }

// Montgomery の掛け算 (8 レーン)。x < 4P、w < P。結果は 2P 未満。
// 積 t = x w の下位 32 bit から q = t * ni mod 2^32 を作り、t + q P の上位 32 bit を取る。
// 偶数レーンは t を右に 32 ずらし、奇数レーンは o の上位 32 bit がもともと奇数レーンにあるので混ぜる。
// 奇数レーンは x と w を右に 32 ずらしてから掛ける (ずらさないと偶数レーンの値と混ざる)。
template <unsigned P> V vmul(V x, V w) {
 const V pv= vsplat<P>(P), niv= vsplat<P>(mc<P>::ni);
 const V xo= _mm256_srli_epi64(x, 32), wo= _mm256_srli_epi64(w, 32);
 const V t= _mm256_mul_epu32(x, w), to= _mm256_mul_epu32(xo, wo);
 const V qe= _mm256_mul_epu32(t, niv), qo= _mm256_mul_epu32(to, niv);
 const V e= _mm256_add_epi64(t, _mm256_mul_epu32(qe, pv));
 const V o= _mm256_add_epi64(to, _mm256_mul_epu32(qo, pv));
 return _mm256_blend_epi32(_mm256_srli_epi64(e, 32), o, 0xAA);
}
// w が全レーン同じとき (率や 4 乗根)。右にずらすのが 1 つ減る。
template <unsigned P> V vmuls(V x, V w) {
 const V pv= vsplat<P>(P), niv= vsplat<P>(mc<P>::ni);
 const V xo= _mm256_srli_epi64(x, 32);
 const V t= _mm256_mul_epu32(x, w), to= _mm256_mul_epu32(xo, w);
 const V qe= _mm256_mul_epu32(t, niv), qo= _mm256_mul_epu32(to, niv);
 const V e= _mm256_add_epi64(t, _mm256_mul_epu32(qe, pv));
 const V o= _mm256_add_epi64(to, _mm256_mul_epu32(qo, pv));
 return _mm256_blend_epi32(_mm256_srli_epi64(e, 32), o, 0xAA);
}

// ひねりを表に持ち、wi = w * (-P^{-1}) mod 2^32 を掛けて商を 1 命令 (vpmulld) で 8 レーン作る形。
// x < 4P、w < P、wi = w * ni。結果は 2P 未満。intrinsics の vpmulld は下位 32 bit だけなので符号は問わない。
// SIMDe の mullo は符号付きで掛けて UBSan に鳴るため、SIMDe のときは vmul / vmuls に回す。
#ifndef NEO_NTT_SIMDE
template <unsigned P> V vmult(V x, V w, V wi) {
 const V pv= vsplat<P>(P);
 const V xo= _mm256_srli_epi64(x, 32), wo= _mm256_srli_epi64(w, 32);
 const V q= _mm256_mullo_epi32(x, wi);
 const V t= _mm256_mul_epu32(x, w), to= _mm256_mul_epu32(xo, wo);
 const V e= _mm256_add_epi64(t, _mm256_mul_epu32(q, pv));
 const V o= _mm256_add_epi64(to, _mm256_mul_epu32(_mm256_srli_epi64(q, 32), pv));
 return _mm256_blend_epi32(_mm256_srli_epi64(e, 32), o, 0xAA);
}
// w が全レーン同じとき (率や 4 乗根、1/n)。
template <unsigned P> V vmults(V x, V w, V wi) {
 const V pv= vsplat<P>(P);
 const V xo= _mm256_srli_epi64(x, 32);
 const V q= _mm256_mullo_epi32(x, wi);
 const V t= _mm256_mul_epu32(x, w), to= _mm256_mul_epu32(xo, w);
 const V e= _mm256_add_epi64(t, _mm256_mul_epu32(q, pv));
 const V o= _mm256_add_epi64(to, _mm256_mul_epu32(_mm256_srli_epi64(q, 32), pv));
 return _mm256_blend_epi32(_mm256_srli_epi64(e, 32), o, 0xAA);
}
#else
template <unsigned P> V vmult(V x, V w, V) { return vmul<P>(x, w); }
template <unsigned P> V vmults(V x, V w, V) { return vmuls<P>(x, w); }
#endif

// 1 の原始 4 乗根 (順) とその逆。段ごとに作り直さない。
template <unsigned P> const V& im_vec() {
 static const V v= vsplat<P>(smont<P>(spow<P>(groot<P>(), u64(P - 1) / 4)));
 return v;
}
template <unsigned P> const V& ii_vec() {
 static const V v= vsplat<P>(smont<P>(spow<P>(groot<P>(), u64(P - 1) - u64(P - 1) / 4)));
 return v;
}
template <unsigned P> u32 im_scalar() {
 static const u32 v= smont<P>(spow<P>(groot<P>(), u64(P - 1) / 4));
 return v;
}
template <unsigned P> u32 ii_scalar() {
 static const u32 v= smont<P>(spow<P>(groot<P>(), u64(P - 1) - u64(P - 1) / 4));
 return v;
}
// n^{-1} mod P。n = 2^e ごとに残す。
template <unsigned P> u32 inv_n_scalar(int n) {
 static thread_local u32 tab[26]= {};
 const int e= __builtin_ctz(unsigned(n));
 if (!tab[e]) tab[e]= spow<P>(unsigned(n), u64(P - 2));
 return tab[e];
}
}  // namespace neo_ntt_avx2_internal
