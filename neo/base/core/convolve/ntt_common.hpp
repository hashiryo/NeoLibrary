#pragma once
// 単独の NTT の核の共通部。核 (1 つの型) のヘッダは、この共通部と実装 (ntt_avx2_impl.hpp か ntt_scalar_impl.hpp) を読んで、
// 既定の核になる型 (ntt_simd.hpp の NttSimd、ntt_scalar.hpp の NttScalar) と default_kernel、default_ntt を置く。
// 実装はどれも dft は DIF で bit 反転の並べ替えをせず、index の 4 進の桁を逆にした順に評価値を置く (2 の指数が奇数のときは
// 最後に基数 2 の段を 1 つ)。idft は DIT でその逆。dft と idft の入出力はどちらもふつうの表現 (ZMod の値)。
// 核の口は convolve_range<K>(a, n, b, m, lo, hi, out)、dft<P>、idft<P>、dft_doubling<P>、even_dft<P>、odd_dft<P>。
// 変換した値を作り置きして使い回す口 (forward、pointwise_mul、pointwise_mul_add、pointwise_add、inverse) も持つ。
// forward が返す NttTransform は、核の内部の表現のまま値を持ち、同じ長さの変換どうしを掛けたり足したりできる。
// pointwise_mul が返すのは「積の変換」なので、inverse を通すと 2 つの元の列の巡回畳み込みになる。
// 小さい積と、NTT に使えない係数の型 (ntt_friendly でない素数、実行時の法 ZMod<0>、ZMod 以外) は Naive に回す。
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <type_traits>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/naive.hpp"

// 1 つの翻訳単位に include する核は 1 本だけ。核のヘッダが自分の印を立て、2 本目を読むと
// #error で止まる。核どうしを比べるときは、提出 (翻訳単位) を分ける。
#ifndef NEO_NTT_KERNEL
#define NEO_NTT_KERNEL_NONE 0
#define NEO_NTT_KERNEL_AVX2 1
#define NEO_NTT_KERNEL_SCALAR 2
#define NEO_NTT_KERNEL NEO_NTT_KERNEL_NONE
#endif

namespace ntt_internal {
using u32= unsigned;
using u64= unsigned long long;

// 単独の NTT の核を既定にしてよい素数か。2^20 までの変換を約束する。
// (名前を外に出さないのは、procon-judge の実験用の核 (_shared/ntt/_kernel_base.hpp) と同じ名前になるため。)
// 素数かどうかは翻訳時の試し割りで見る (6 KB ある is_prime.hpp を読むと、提出の大きさの上限に響く)。
template <unsigned P> constexpr bool ntt_friendly= P > 2 && (P - 1) % (1u << 20) == 0 && [] {
 for (unsigned d= 3; d <= P / d; d+= 2)
  if (P % d == 0) return false;
 return true;
}();

template <unsigned P> ZMod<P> pow_mod(ZMod<P> a, u64 e) {
 ZMod<P> r= 1;
 while (e) {
  if (e & 1) r*= a;
  a*= a, e>>= 1;
 }
 return r;
}

// mod は素数。mod - 1 の素因数を集め、どの p でも g^((mod-1)/p) != 1 となる最小の g を返す。
template <unsigned P> const ZMod<P>& primitive_root() {
 static const ZMod<P> g= [] {
  u32 n= P - 1;
  std::vector<u32> ps;
  for (u32 p= 2; u64(p) * p <= n; ++p) {
   if (n % p) continue;
   ps.push_back(p);
   while (n % p == 0) n/= p;
  }
  if (n > 1) ps.push_back(n);
  for (u32 g= 2;; ++g) {
   bool ok= true;
   for (u32 p: ps)
    if (pow_mod(ZMod<P>(g), (P - 1) / p) == ZMod<P>(1)) {
     ok= false;
     break;
    }
   if (ok) return ZMod<P>(g);
  }
 }();
 return g;
}

// 長さ n の変換から、偶数次の部分の長さ n/2 の変換を a[0..n/2) に作る。
// 並びが 4 進の桁の逆なので、対になる評価点は隣どうしではない (長さ n/2 が 4 の冪か、2 * 4 の冪かで変わる)。
// 段の並びに依らないよう、ふつうの値のまま u64 の剰余で書く (AVX2 の実装でも同じものを使う)。
template <unsigned P> void even_dft_impl(ZMod<P>* a, int n) {
 const int m= n>> 1;
 const ZMod<P> iv2= ZMod<P>(2).inv();
 if (__builtin_ctz(unsigned(n)) & 1) {
  // 長さ n/2 が 4 の冪。位置 2j と 2j + 1 が対 (上位の桁が 0 と 2)。
  for (int j= 0; j < m; ++j) a[j]= (a[2 * j] + a[2 * j + 1]) * iv2;
 } else {
  // 長さ n/2 が 2 * 4 の冪。位置 i と i + 2 が対 (i = 4 (j>>1) + (j&1) で、上位の桁が (j&1) と (j&1) + 2)。
  for (int j= 0; j < m; ++j) {
   const int i= ((j>> 1)<< 2) | (j & 1);
   a[j]= (a[i] + a[i + 2]) * iv2;
  }
 }
}

// 長さ n の変換から、奇数次の部分の長さ n/2 の変換を a[0..n/2) に作る。
// 評価点の番号 q は、出力の位置 j の 4 進の桁を逆にした数 (と、その最上位の桁)。ω_n^{-q} を段の差分で掛け進める。
template <unsigned P> void odd_dft_impl(ZMod<P>* a, int n) {
 const int e= __builtin_ctz(unsigned(n));
 const int m= n>> 1;
 const ZMod<P> g= primitive_root<P>();
 const ZMod<P> wi= pow_mod(g, u64(P - 1) - u64(P - 1) / unsigned(n));
 // 出力の位置を 1 進めるごとに掛ける因子。位取りの D 桁で、下から t 桁が 3 のとき δ_t = 5 * 4^{D-1-t} - 4^D だけ q が変わる。
 const int D= (e & 1) ? (e>> 1) : (e>> 1) - 1;
 ZMod<P> step[16];
 const u64 p4= D ? 1ull << (2 * D) : 1;
 const ZMod<P> w4p= pow_mod(g, u64(P - 1) / unsigned(n) * p4);  // ω_n^{+4^D}
 const ZMod<P> w4i= pow_mod(wi, p4);  // ω_n^{-4^D}
 for (int t= 0; t < D; ++t) step[t]= pow_mod(wi, 5ull << (2 * (D - 1 - t))) * w4p;
 if (e & 1) {
  // 長さ n/2 が 4 の冪。位置 2j と 2j + 1 が対で、q は j の 4 進の桁を逆にした数。
  ZMod<P> base= ZMod<P>(2).inv();
  for (int j= 0; j < m; ++j) {
   a[j]= (a[2 * j] - a[2 * j + 1]) * base;
   if (j + 1 < m) base*= step[__builtin_ctz(~unsigned(j))>> 1];
  }
 } else {
  // 長さ n/2 が 2 * 4 の冪。位置 4j と 4j + 2、4j + 1 と 4j + 3 が対で、q は 4 進の桁の逆に最上位の桁 (0 か 1) を足した数。
  const ZMod<P> iv2= ZMod<P>(2).inv();
  ZMod<P> base= iv2;
  const int mm= m>> 1;
  for (int j= 0; j < mm; ++j) {
   a[2 * j]= (a[4 * j] - a[4 * j + 2]) * base;
   a[2 * j + 1]= (a[4 * j + 1] - a[4 * j + 3]) * (base * w4i);
   if (j + 1 < mm) base*= step[__builtin_ctz(~unsigned(j))>> 1];
  }
 }
}

template <class K> struct static_ntt_mod: std::false_type {
 static constexpr unsigned mod= 0;
};
template <unsigned P> struct static_ntt_mod<ZMod<P>>: std::bool_constant<ntt_friendly<P>> {
 static constexpr unsigned mod= P;
};

// 変換した値。長さ l の変換を核の内部の表現のまま持ち、data[i] (i < len) に i 番目の評価点の値が入る。
// 並びと値の表現は実装が決め、外からは読まない (forward が作り、pointwise_* と inverse が受ける)。
// len は変換の長さで、pointwise_* は len の等しいものだけを受ける。
template <class K> struct NttTransform;
template <unsigned P> struct NttTransform<ZMod<P>> {
 std::vector<ZMod<P>> data;
 int len= 0;
};

// 既定の核の型。核のヘッダが ntt_friendly な ZMod<P> の特殊化を置く。核を include していないと、
// typename default_ntt<Z>::type を引くところで、不完全な型のエラーになる。
template <class K> struct default_ntt;
}  // namespace ntt_internal
