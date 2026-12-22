#pragma once
// AVX2 の実装。核のヘッダ (ntt_simd.hpp) が読む。x86 では intrinsics、それ以外は SIMDe で、同じソースが通る。
// 長さ l = 8 m の変換は、続いた 8 個の係数を 1 本のベクトルにし、添字の上の桁についての長さ m の DFT だけを回す。
// 残るのは m 個の葉で、葉 i は多項式を x^8 - w で割った余り (w は 1 の m 乗根)。ひねりは全レーン同じになり、積は葉ごとに取る。
// 葉 i の重みは w = η^{rev(i)} (η は 1 の原始 m 乗根、rev は i の 2 進の桁を逆にした数)。
// 値はふつうの表現で持ち、段の間は 2P 未満に保つ。定数は Shoup の方法で掛け、葉の積の和は Montgomery でまとめて落とす。
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <utility>
#include <vector>
#include "neo/base/core/convolve/ntt_avx2_tools.hpp"

// GCC の -O2 は段の内側の組み方が甘く、O3 と unroll-loops で self-ntt-convolution が 8% ほど速い
// (procon-judge の核の 12 本目で測った)。clang はこの pragma を知らないので、そのまま -O2 で組まれる。
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3,unroll-loops")
#define NEO_NTT_AVX2_PUSHED 1
#endif

namespace neo_ntt_avx2_internal {

// 32 bit の下位だけの積。intrinsics の vpmulld は下位 32 bit だけなので符号は問わない。
// SIMDe の mullo は符号付きで掛けて UBSan に鳴るので、SIMDe のときは 2 本の mul_epu32 で作る。
#ifndef NEO_NTT_SIMDE
template <unsigned P> V vpmulld(V a, V b) { return _mm256_mullo_epi32(a, b); }
#else
template <unsigned P> V vpmulld(V a, V b) {
 const V e= _mm256_mul_epu32(a, b);
 const V o= _mm256_mul_epu32(_mm256_srli_epi64(a, 32), _mm256_srli_epi64(b, 32));
 return _mm256_blend_epi32(e, _mm256_slli_epi64(o, 32), 0xAA);
}
#endif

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

// 以下、表。どれも長さごとに 1 回だけ作って残す。
template <unsigned P> struct tables {
 static inline thread_local u32 *stage[2][26]= {}, *leaf[26]= {}, *pair[26]= {}, *root[2][26]= {}, unity[2][30]= {};
};
inline int log2i(int n) { return __builtin_ctz(unsigned(n)); }
// 1 の原始 n 乗根 (inv ならその逆)。
template <unsigned P> u32 unity_root(int n, bool inv) {
 u32& r= tables<P>::unity[inv][log2i(n)];
 if (!r) {
  const u64 e= u64(P - 1) / unsigned(n);
  r= spow<P>(groot<P>(), inv ? P - 1 - e : e);
 }
 return r;
}
// dst[i] = src[i] * c mod P (0 <= i < n)。c は P 未満で、結果も P 未満。
template <unsigned P> void table_mul(u32* dst, const u32* src, int n, u32 c) {
 const factor f= splat<P>(c);
 int i= 0;
 for (; i + 8 <= n; i+= 8) vstore<P>(dst + i, vcanon<P>(vscale<P>(vload<P>(src + i), f)));
 for (; i < n; ++i) dst[i]= u32(u64(src[i]) * c % P);
}
// q[i] = floor(w[i] 2^32 / P)。r = w[i] 2^32 mod P とすると q[i] P = w[i] 2^32 - r なので、下位 32 bit で q[i] = r * (-P^{-1})。
template <unsigned P> void table_quot(u32* q, const u32* w, int n) {
 const V r2= vsplat<P>(mc<P>::r2), niv= vsplat<P>(mc<P>::ni);
 int i= 0;
 for (; i + 8 <= n; i+= 8) vstore<P>(q + i, vpmulld<P>(vcanon<P>(vmuls<P>(vload<P>(w + i), r2)), niv));
 for (; i < n; ++i) q[i]= shoup_q<P>(w[i]);
}
// 段 (区画が L ベクトル) のひねり。h = L / 4、ζ を 1 の原始 L 乗根 (inv ならその逆) として、[ζ^{2j} | ζ^j | ζ^{3j} | それぞれの商] の 6 h 個。
template <unsigned P> const u32* stage_table(int L, bool inv) {
 u32*& tb= tables<P>::stage[inv][log2i(L)];
 if (!tb) {
  const int h= L >> 2;
  tb= table_alloc(6 * h);
  const u32 z= unity_root<P>(L, inv);
  u32* w= tb;
  // w[0..n) から w[n..2n) を、比 r^n を掛けて作る。
  for (u32 r : {u32(u64(z) * z % P), z, u32(u64(z) * z % P * z % P)}) {
   w[0]= 1;
   for (int n= 1; n < h; n*= 2) table_mul<P>(w + n, w, n, r), r= u32(u64(r) * r % P);
   w+= h;
  }
  table_quot<P>(w, tb, 3 * h);
 }
 return tb;
}
// w[i] = g^{rev(i)} (0 <= i < m)。
template <unsigned P> void rev_powers(u32* w, int m, u32 g) {
 w[0]= 1;
 for (int n= 1; n < m; n*= 2) table_mul<P>(w + n, w, n, spow<P>(g, u64(m / (2 * n))));
}
// 葉の重み m 個と、その商。
template <unsigned P> const u32* leaf_table(int m) {
 u32*& tb= tables<P>::leaf[log2i(m)];
 if (!tb) tb= table_alloc(2 * m), rev_powers<P>(tb, m, unity_root<P>(m, false)), table_quot<P>(tb + m, tb, m);
 return tb;
}

// 以下、段。
// 基数 4 の段 (区画が L ベクトル)。順変換は DIF、逆変換 (inv) は DIT で、逆変換の 1/4 は掛けない。変換の並びを 2 進の逆順にするので、4 つの区画のうち中の 2 つを入れ替えて置く。
// L を翻訳時に決めるときは LC に渡す。pad が正なら、添字の bit pad が立つベクトルを飛ばす。
// half なら、区画の後ろ半分を、順変換では 0 とみなして読まず、逆変換では要らないので書かない。
template <unsigned P, bool inv, int LC= 0, bool half= false> void stage4(u32* d, int nv, int L, int pad= 0) {
 if constexpr (LC != 0) L= LC;
 const int h= L >> 2, run= LC == 0 && pad ? pad : h;
 const u32* t= h > 1 ? stage_table<P>(L, inv) : nullptr;
 const factor im= splat<P>(unity_root<P>(4, inv));
 for (int b= 0; b < nv; b+= L)
  for (int s= 0; s < h; s+= 2 * run)
#pragma GCC unroll 2
   for (int j= s; j < s + run; ++j) {
    u32 *p0= d + 8 * (b + j), *p1= p0 + 8 * h, *p2= p1 + 8 * h, *p3= p2 + 8 * h;
    const auto twist= [&](V x, int k) { return h > 1 ? vscale<P>(x, splat<P>(t[(k - 1) * h + j], t[(k + 2) * h + j])) : x; };
    const V u0= vload<P>(p0), u1= vload<P>(p1);
    if constexpr (!inv) {
     V a= u0, b= u0, c= u1, e= u1;
     if constexpr (!half) {
      const V u2= vload<P>(p2), u3= vload<P>(p3);
      a= vlow<P>(vplus<P>(u0, u2)), b= vlow<P>(vdiff<P>(u0, u2)), c= vlow<P>(vplus<P>(u1, u3)), e= vdiff<P>(u1, u3);
     }
     e= vscale<P>(e, im);
     const V y1= vdiff<P>(a, c), y2= vplus<P>(b, e), y3= vdiff<P>(b, e);
     vstore<P>(p0, vlow<P>(vplus<P>(a, c)));
     vstore<P>(p1, h > 1 ? twist(y1, 1) : vlow<P>(y1));
     vstore<P>(p2, h > 1 ? twist(y2, 2) : vlow<P>(y2));
     vstore<P>(p3, h > 1 ? twist(y3, 3) : vlow<P>(y3));
    } else {
     const V y1= twist(u1, 1), y2= twist(vload<P>(p2), 2), y3= twist(vload<P>(p3), 3);
     const V a= vlow<P>(vplus<P>(u0, y1)), b= vlow<P>(vdiff<P>(u0, y1)), c= vlow<P>(vplus<P>(y2, y3));
     const V e= vscale<P>(vdiff<P>(y2, y3), im);
     vstore<P>(p0, vlow<P>(vplus<P>(a, c)));
     vstore<P>(p1, vlow<P>(vplus<P>(b, e)));
     if constexpr (!half) vstore<P>(p2, vlow<P>(vdiff<P>(a, c))), vstore<P>(p3, vlow<P>(vdiff<P>(b, e)));
    }
   }
}
// 区画 NV ベクトルの、長さ L 以下の段。2 の指数が奇数なら、いちばん下に基数 2 の段 (ひねりは 1) を置く。
template <unsigned P, bool inv, int NV, int L= NV> void stages(u32* d) {
 if constexpr (L >= 4) {
  if constexpr (inv) stages<P, inv, NV, L / 4>(d);
  stage4<P, inv, L>(d, NV, L);
  if constexpr (!inv) stages<P, inv, NV, L / 4>(d);
 } else if constexpr (L == 2) {
  for (int b= 0; b < NV; b+= 2, d+= 16) {
   const V u= vload<P>(d), v= vload<P>(d + 8);
   vstore<P>(d, vlow<P>(vplus<P>(u, v))), vstore<P>(d + 8, vlow<P>(vdiff<P>(u, v)));
  }
 }
}
// 残りの段をまとめて回す区画 (タイル) のベクトル数。8 KB で、L1 に収まる。
constexpr int tile_vec= 256;
template <unsigned P, bool inv> void tile(u32* d, int nv) {
 [&]<int... e>(std::integer_sequence<int, e...>) { ((nv == 1 << e ? stages<P, inv, 1 << e>(d) : void()), ...); }(std::make_integer_sequence<int, 9>());
}
struct no_leaf {
 void operator()(int, int) const {}
};
// 深さ優先で全部の段を回す。fwd なら a (と、null でなければ b) を順変換で下ろし、区画の葉に着くたびに leaf(先頭の葉, 葉の数) を呼び、inv なら a を逆変換で戻す。
// zero と drop は 0 か 2 の冪。添字の bit zero が立つベクトルは順変換の入力で 0、bit drop が立つベクトルは逆変換の出力で要らない所とみなし、その bit より上の桁の段では丸ごと飛ばす。
template <unsigned P, bool fwd, bool inv, class F= no_leaf> void walk(u32* a, u32* b, int nv, int zero= 0, int drop= 0, const F& leaf= {}, int first= 0) {
 const int h= nv >> 2;
 const bool half_in= zero && 2 * zero == nv, half_out= drop && 2 * drop == nv;
 if (zero >= h || nv < 64) zero= 0;
 if (drop >= h || nv < 64) drop= 0;
 if (nv <= tile_vec && !zero && !drop) {
  for (u32* d : {a, b})
   if (fwd && d) {
    if (half_in) std::fill(d + 4 * nv, d + 8 * nv, 0);
    tile<P, false>(d, nv);
   }
  leaf(first, nv);
  if constexpr (inv) tile<P, true>(a, nv);
  return;
 }
 for (u32* d : {a, b})
  if (fwd && d) half_in ? stage4<P, false, 0, true>(d, nv, nv) : stage4<P, false>(d, nv, nv, zero);
 for (int t= 0; t < 4; ++t) walk<P, fwd, inv>(a + 8 * t * h, b ? b + 8 * t * h : nullptr, h, zero, drop, leaf, first + t * h);
 if constexpr (inv) half_out ? stage4<P, true, 0, true>(a, nv, nv) : stage4<P, true>(a, nv, nv, drop);
}

// 以下、葉の積。変換は葉 m 個で、葉 first, ..., first + count - 1 を回す。
// 積の和は R で割られて出るので、R を掛けて戻す。逆変換の段が残す m 倍も、ここで 1 / m を掛けて消す。
template <unsigned P> u32 product_scale(int m) { return u32(u64(mc<P>::r) * inv_n_scalar<P>(m) % P); }

// dst = a b / m。add なら dst += a b / m。dst は a や b と同じでもよい。
// 窓 [w a | a] を置き、a を 1 つずつ回した列を 8 回の読み出しで作る。書いた窓をすぐ読むと待つので、窓は 1 つ先に作る。
// a は 2^30 未満なので w a は 1.25P 未満になり、8 項の和に還元で足す分を加えても 2^64 に収まる。
template <unsigned P, bool add> void leaf_mul(u32* dst, const u32* a, const u32* b, int m, int first, int count) {
 const u32* lw= leaf_table<P>(m);
 const factor c= splat<P>(product_scale<P>(m));
 const V pv= vsplat<P>(P), niv= vsplat<P>(mc<P>::ni);
 alignas(32) u32 win[2][16], ys[2][8];
 const auto build= [&](int i) {
  const V x= vcanon<P>(vload<P>(a + 8 * i));
  vstore<P>(win[i & 1], vscale<P>(x, splat<P>(lw[i], lw[m + i]))), vstore<P>(win[i & 1] + 8, x), vstore<P>(ys[i & 1], vcanon<P>(vload<P>(b + 8 * i)));
 };
 build(first);
 for (int i= first; i < first + count; ++i) {
  if (i + 1 < first + count) build(i + 1);
  const u32 *x= win[i & 1] + 8, *y= ys[i & 1];
  // 偶数レーンの積は x を j だけずらした列の偶数レーン、奇数レーンの積は 1 つ前の列の偶数レーンから取る。
  V prev= vload<P>(x), yj= vsplat<P>(y[0]);
  V e= _mm256_mul_epu32(prev, yj), o= _mm256_mul_epu32(_mm256_srli_epi64(prev, 32), yj);
#pragma GCC unroll 8
  for (int j= 1; j < 8; ++j) {
   const V cur= vload<P>(x - j);
   yj= vsplat<P>(y[j]);
   e= _mm256_add_epi64(e, _mm256_mul_epu32(cur, yj)), o= _mm256_add_epi64(o, _mm256_mul_epu32(prev, yj));
   prev= cur;
  }
  e= _mm256_add_epi64(e, _mm256_mul_epu32(_mm256_mul_epu32(e, niv), pv));
  o= _mm256_add_epi64(o, _mm256_mul_epu32(_mm256_mul_epu32(o, niv), pv));
  V r= vscale<P>(_mm256_blend_epi32(_mm256_srli_epi64(e, 32), o, 0xAA), c);
  if constexpr (add) r= vlow<P>(vplus<P>(vload<P>(dst + 8 * i), r));
  vstore<P>(dst + 8 * i, r);
 }
}

// 以下、葉を 8 個ずつ転置し、葉 1 つを 1 レーンに置いて回すもの。
inline void transpose8(V* r) {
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
// P - x。x <= P。
template <unsigned P> V vneg(V x) { return _mm256_sub_epi32(vsplat<P>(P), x); }
// 積の和。偶数レーンと奇数レーンを別の 64 bit に貯める。
struct sum64 {
 V e= _mm256_setzero_si256(), o= _mm256_setzero_si256();
 void add(V x, V y, bool twice= false) {
  V p= _mm256_mul_epu32(x, y), q= _mm256_mul_epu32(_mm256_srli_epi64(x, 32), _mm256_srli_epi64(y, 32));
  if (twice) p= _mm256_add_epi64(p, p), q= _mm256_add_epi64(q, q);
  e= _mm256_add_epi64(e, p), o= _mm256_add_epi64(o, q);
 }
 // R で割る。和は 8 P^2 以下で、結果は 2P 未満。
 template <unsigned P> V reduce() const {
  const V pv= vsplat<P>(P), niv= vsplat<P>(mc<P>::ni);
  const V p= _mm256_add_epi64(e, _mm256_mul_epu32(_mm256_mul_epu32(e, niv), pv)), q= _mm256_add_epi64(o, _mm256_mul_epu32(_mm256_mul_epu32(o, niv), pv));
  return vlow<P>(_mm256_blend_epi32(_mm256_srli_epi64(p, 32), q, 0xAA));
 }
};

// 以下、a(x) b(-x) の形の積。葉は x^8 - w の余りなので、x を -x に替えても同じ葉に収まる。
// 葉 2 k と 2 k + 1 の重みは w と -w なので、この 2 つを対にする。x^2 = u の多項式としては u^4 - w と u^4 + w の余りで、2 つを合わせると、長さ半分の変換の葉 k (u^8 - w^2) になる。
// 対 8 つごとに [w | 商 | s / w | 商] の 32 個。s = product_scale(m)。
template <unsigned P> const u32* pair_table(int m) {
 u32*& tb= tables<P>::pair[log2i(m)];
 if (!tb) {
  tb= table_alloc(2 * m);
  const u32* w= leaf_table<P>(m);
  for (int k= 0; k < m / 2; k+= 8) {
   u32* t= tb + 4 * k;
   u64 pre[9]= {1};
   for (int i= 0; i < 8; ++i) t[i]= w[2 * (k + i)], pre[i + 1]= pre[i] * t[i] % P;
   u64 inv= u64(spow<P>(u32(pre[8]), P - 2)) * product_scale<P>(m) % P;
   for (int i= 8; i--;) t[16 + i]= u32(inv * pre[i] % P), inv= inv * t[i] % P;
   table_quot<P>(t + 8, t, 8), table_quot<P>(t + 24, t + 16, 8);
  }
 }
 return tb;
}
// 対 k, ..., k + 7 の片側を読み、r[j] のレーン i を、i 番目の葉の x^j の係数にする。値は P 未満。
// flip なら x を -x に替える。
template <unsigned P, bool flip> void load_pairs(const u32* d, int k, int side, V* r) {
#pragma GCC unroll 8
 for (int i= 0; i < 8; ++i) r[i]= vcanon<P>(vload<P>(d + 8 * (2 * (k + i) + side)));
 transpose8(r);
 if constexpr (flip)
#pragma GCC unroll 4
  for (int j= 1; j < 8; j+= 2) r[j]= vneg<P>(r[j]);
}
// dst(x^2) x^par = a(x) b(-x) の、次数の偶奇が par の部分。a と b は葉 m 個、dst は葉 m / 2 個で、dst は a や b と同じでもよい。
// square は a = b の印で、対称な項をまとめる。
template <unsigned P, int par, bool square> void graeffe(u32* dst, const u32* a, const u32* b, int m) {
 const factor s= splat<P>(product_scale<P>(m));
 for (int k= 0; k < m / 2; k+= 8) {
  const u32* t= pair_table<P>(m) + 4 * k;
  const factor w= {vload<P>(t), vload<P>(t + 8)}, c= {vload<P>(t + 16), vload<P>(t + 24)};
  V v[2][4];
  for (int side= 0; side < 2; ++side) {
   V x[8], y[8], wy[8];
   load_pairs<P, false>(a, k, side, x);
   load_pairs<P, true>(b, k, side, y);
#pragma GCC unroll 8
   for (int j= square ? 4 : 1 + par; j < 8; ++j) wy[j]= vcanon<P>(vscale<P, true>(y[j], w)), wy[j]= side ? vneg<P>(wy[j]) : wy[j];
#pragma GCC unroll 4
   for (int r= 0; r < 4; ++r) {
    const int d= 2 * r + par;
    sum64 z;
#pragma GCC unroll 8
    for (int i= 0; i < 8; ++i) {
     const int j= (d - i) & 7;
     if (!square || i <= j) z.add(x[i], i <= d ? y[j] : wy[j], square && i < j);
    }
    v[side][r]= z.reduce<P>();
   }
  }
  V r[8];
#pragma GCC unroll 4
  for (int i= 0; i < 4; ++i) r[i]= vscale<P>(vplus<P>(v[0][i], v[1][i]), s), r[i + 4]= vscale<P, true>(vdiff<P>(v[0][i], v[1][i]), c);
  transpose8(r);
#pragma GCC unroll 8
  for (int i= 0; i < 8; ++i) vstore<P>(dst + 8 * (k + i), r[i]);
 }
}
// dst(x) = p(x^2) q(-x)。p は葉 m / 2 個、q と dst は葉 m 個で、dst は q と同じでもよい。
template <unsigned P> void graeffe_up(u32* dst, const u32* p, const u32* q, int m) {
 const factor s= splat<P>(product_scale<P>(m));
 for (int k= 0; k < m / 2; k+= 8) {
  const u32* t= pair_table<P>(m) + 4 * k;
  const factor w= {vload<P>(t), vload<P>(t + 8)};
  // p の葉は u^8 - w^2 の余りなので、u^4 = ±w を入れて 4 次に下げる。
  V f[8];
#pragma GCC unroll 8
  for (int i= 0; i < 8; ++i) f[i]= vload<P>(p + 8 * (k + i));
  transpose8(f);
#pragma GCC unroll 4
  for (int i= 4; i < 8; ++i) f[i]= vscale<P, true>(f[i], w);
  for (int side= 0; side < 2; ++side) {
   V x[4], wx[4], y[8], r[8];
   load_pairs<P, true>(q, k, side, y);
#pragma GCC unroll 4
   for (int i= 0; i < 4; ++i) {
    x[i]= vcanon<P>(vscale<P>(side ? vdiff<P>(f[i], f[i + 4]) : vplus<P>(f[i], f[i + 4]), s));
    wx[i]= vcanon<P>(vscale<P, true>(x[i], w)), wx[i]= side ? vneg<P>(wx[i]) : wx[i];
   }
#pragma GCC unroll 8
   for (int d= 0; d < 8; ++d) {
    sum64 z;
#pragma GCC unroll 4
    for (int i= 0; i < 4; ++i) z.add(2 * i <= d ? x[i] : wx[i], y[(d - 2 * i) & 7]);
    r[d]= z.reduce<P>();
   }
   transpose8(r);
#pragma GCC unroll 8
   for (int i= 0; i < 8; ++i) vstore<P>(dst + 8 * (2 * (k + i) + side), r[i]);
  }
 }
}

// 以下、1 点ごとの値まで下ろす変換 (dft と idft)。葉の変換のあとに、葉の中の長さ 8 の DFT を回す。
// 葉 i の評価点は z θ^t (θ は 1 の原始 8 乗根、t = 0, ..., 7) で、z = ω^{rev(i)} (ω は 1 の原始 8 m 乗根)。
// rev(8 q + r) = rev(8 q) + rev(r) なので、表は ω^{rev(r)} の 8 個と、8 個おきの ω^{rev(8 q)} だけにする (Montgomery の表現)。
template <unsigned P> const u32* root_table(int m, bool inv) {
 u32*& tb= tables<P>::root[inv][log2i(m)];
 if (!tb) {
  tb= table_alloc(8 + m / 8);
  std::vector<u32> z(m);
  rev_powers<P>(z.data(), m, unity_root<P>(8 * m, inv));
  for (int r= 0; r < 8; ++r) tb[r]= smont<P>(z[r]);
  for (int q= 0; q < m / 8; ++q) tb[8 + q]= smont<P>(z[8 * q]);
 }
 return tb;
}
// 葉 m 個 (8 の倍数) を 1 点ごとの値にする。inv ならその逆で、1 / (8 m) も掛ける。
template <unsigned P, bool inv> void leaf_dft(u32* d, int m) {
 const u32* t= root_table<P>(m, inv);
 const V th= vsplat<P>(smont<P>(unity_root<P>(8, inv))), im= vsplat<P>(smont<P>(unity_root<P>(4, inv)));
 const factor c= splat<P>(inv_n_scalar<P>(8 * m));
 for (int q= 0; q < m / 8; ++q, d+= 64) {
  // 倍率。1 段目は x^4 ∓ z^4、2 段目は x^2 ∓ z^2 と x^2 ∓ i z^2、3 段目は根 ±z、±i z、±θ z、±i θ z。
  V z[4], y[2], x[8];
  z[0]= vmuls<P>(vload<P>(t), vsplat<P>(t[8 + q])), z[1]= vmuls<P>(z[0], im), z[2]= vmuls<P>(z[0], th), z[3]= vmuls<P>(z[1], th);
  y[0]= vcanon<P>(vmul<P>(z[0], vcanon<P>(z[0]))), y[1]= vcanon<P>(vmuls<P>(y[0], im));
  const V s= vcanon<P>(vmul<P>(y[0], y[0]));
#pragma GCC unroll 4
  for (int i= 0; i < 4; ++i) z[i]= vcanon<P>(inv ? vscale<P>(z[i], c) : z[i]);
  // (a, b) -> (a + b w, a - b w) と、その逆の (a + b, (a - b) w)。
  const auto step= [](V& a, V& b, V w) {
   const V e= inv ? b : vmul<P>(b, w), f= vdiff<P>(a, e);
   a= vlow<P>(vplus<P>(a, e)), b= inv ? vmul<P>(f, w) : vlow<P>(f);
  };
#pragma GCC unroll 8
  for (int i= 0; i < 8; ++i) x[i]= vload<P>(d + 8 * i);
  if constexpr (!inv) {
   transpose8(x);
#pragma GCC unroll 4
   for (int i= 0; i < 4; ++i) step(x[i], x[i + 4], s);
#pragma GCC unroll 4
   for (int i : {0, 1, 4, 5}) step(x[i], x[i + 2], y[i >> 2]);
#pragma GCC unroll 4
   for (int i= 0; i < 4; ++i) step(x[2 * i], x[2 * i + 1], z[i]);
  } else {
#pragma GCC unroll 4
   for (int i= 0; i < 4; ++i) step(x[2 * i], x[2 * i + 1], z[i]), x[2 * i]= vscale<P>(x[2 * i], c);
#pragma GCC unroll 4
   for (int i : {0, 1, 4, 5}) step(x[i], x[i + 2], y[i >> 2]);
#pragma GCC unroll 4
   for (int i= 0; i < 4; ++i) step(x[i], x[i + 4], s);
   transpose8(x);
  }
#pragma GCC unroll 8
  for (int i= 0; i < 8; ++i) vstore<P>(d + 8 * i, x[i]);
 }
}

// 長さ 64 未満の dft と idft。基数 2 で、ひねりは掛け進めて作る。
template <bool inv, unsigned P> void small_dft(ZMod<P>* a, int n) {
 for (int h= inv ? 1 : n / 2; 0 < h && h < n; h= inv ? 2 * h : h / 2) {
  const ZMod<P> r= unity_root<P>(2 * h, inv);
  ZMod<P> w= 1;
  for (int j= 0; j < h; ++j, w*= r)
   for (int i= j; i < n; i+= 2 * h) {
    const ZMod<P> x= a[i], y= inv ? a[i + h] * w : a[i + h];
    a[i]= x + y, a[i + h]= inv ? x - y : (x - y) * w;
   }
 }
 if constexpr (inv)
  for (int i= 0; i < n; ++i) a[i]*= ZMod<P>(inv_n_scalar<P>(n));
}

// 畳み込みの作業の配列。前半を a、後半を b の変換に使う。小さい畳み込みを何度も呼ぶ道具のために残し、どの素数の畳み込みも同じ領域を使う。
// 長さが 2^14 を超えたら最初から 2 MB 取り、huge page に載せる。
inline u32* conv_work(int l) {
 static thread_local abuf w;
 if (w.n < 2 * l) w.assign(l <= (1 << 14) ? 2 * l : std::max(2 * l, 1 << 19));
 return w.p;
}
}  // namespace neo_ntt_avx2_internal

namespace ntt_internal {
static_assert(sizeof(ZMod<998244353>) == 4 && alignof(ZMod<998244353>) == 4, "AVX2 の実装は ZMod を u32 として読む");
// 核の口 (ntt_common.hpp の Kernel) に渡す実装。
struct Avx2 {
 template <unsigned P> static u32* words(ZMod<P>* a) { return reinterpret_cast<u32*>(a); }
 template <unsigned P> static const u32* words(const ZMod<P>* a) { return reinterpret_cast<const u32*>(a); }
 template <unsigned P> static void convolve(const ZMod<P>* a, int n, const ZMod<P>* b, int m, int lo, int hi, int l, ZMod<P>* out) {
  using namespace neo_ntt_avx2_internal;
  u32 *fa= conv_work(l), *fb= a == b && n == m ? nullptr : fa + l;
  const int half= std::max(n, m) <= l / 2 ? l / 2 : 0, top= half ? half : l;  // 後ろ半分が両方とも 0 なら、そこは埋めない
  std::copy(words(a), words(a) + n, fa), std::fill(fa + n, fa + top, 0);
  if (fb) std::copy(words(b), words(b) + m, fb), std::fill(fb + m, fb + top, 0);
  neo_ntt_avx2_internal::walk<P, true, true>(fa, fb, l / 8, half / 8, 0, [&](int i, int count) { leaf_mul<P, false>(fa, fa, fb ? fb : fa, l / 8, i, count); });
  std::copy(fa + lo, fa + hi, words(out));
 }
 template <bool inv, unsigned P> static void walk(ZMod<P>* a, int l, int pad) { neo_ntt_avx2_internal::walk<P, !inv, inv>(words(a), nullptr, l / 8, inv ? 0 : pad / 8, inv ? pad / 8 : 0); }
 template <bool inv, unsigned P> static void dft(ZMod<P>* a, int n) {
  if (n < 64) return neo_ntt_avx2_internal::small_dft<inv>(a, n);
  if constexpr (!inv) walk<false>(a, n, 0);
  neo_ntt_avx2_internal::leaf_dft<P, inv>(words(a), n / 8);
  if constexpr (inv) walk<true>(a, n, 0);
 }
 template <bool add, unsigned P> static void mul(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l) { neo_ntt_avx2_internal::leaf_mul<P, add>(words(dst), words(a), words(b), l / 8, 0, l / 8); }
 template <bool fwd, unsigned P> static void product(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l, int zero, int drop) {
  neo_ntt_avx2_internal::walk<P, fwd, true>(words(dst), nullptr, l / 8, zero / 8, drop / 8, [&](int i, int count) { neo_ntt_avx2_internal::leaf_mul<P, false>(words(dst), words(a), words(b), l / 8, i, count); });
 }
 template <int par, unsigned P> static void graeffe(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l) {
  if (par == 0 && a == b) neo_ntt_avx2_internal::graeffe<P, 0, true>(words(dst), words(a), words(a), l / 8);
  else neo_ntt_avx2_internal::graeffe<P, par, false>(words(dst), words(a), words(b), l / 8);
 }
 template <unsigned P> static void graeffe_up(ZMod<P>* dst, const ZMod<P>* p, const ZMod<P>* q, int l) { neo_ntt_avx2_internal::graeffe_up<P>(words(dst), words(p), words(q), l / 8); }
};
}  // namespace ntt_internal

#if defined(NEO_NTT_AVX2_PUSHED)
#pragma GCC pop_options
#undef NEO_NTT_AVX2_PUSHED
#endif
