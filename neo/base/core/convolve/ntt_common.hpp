#pragma once
// 単独の NTT の核の共通部。核のヘッダ (ntt_simd.hpp、ntt_scalar.hpp) は、自分の実装を下の Kernel に渡して核の型 (NttSimd、NttScalar) を作り、default_kernel と default_ntt も置く。
// どちらの核も口は同じで、変換は 2 通りある。
//   forward と inverse: 核の計算しやすい所で止めた変換。中身は核の内部の表現で、積の関数 (mul、times、product、graeffe、graeffe_up) に渡す。
//   長さ 2 l の変換の前半は、同じ列を x^l - 1 で割った余りの長さ l の変換と同じになる。
//   dft と idft: 1 点ごとの値まで下ろす変換。評価点の並びは核が決め、長さが同じならいつも同じになる。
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

template <class K> struct static_ntt_mod: std::false_type {
 static constexpr unsigned mod= 0;
};
template <unsigned P> struct static_ntt_mod<ZMod<P>>: std::bool_constant<ntt_friendly<P>> {
 static constexpr unsigned mod= P;
};

// 核の型の中身。Impl は実装 (ntt_avx2_impl.hpp の Avx2 か、ntt_scalar_impl.hpp の Scalar)。
template <class Impl> struct Kernel {
 using impl= Impl;
 // 変換は、続いた LANES 個の係数を 1 つとみなした、長さ l / LANES の DFT。積の結果 (mul など) は、変換の積を l / LANES で割ったもの。
 static constexpr int LANES= Impl::LANES;
 // out[k - lo] = Σ_{i+j=k} a[i] b[j] (lo <= k < hi)。n >= 1、m >= 1、0 <= lo < hi <= n + m - 1。
 template <class K> static void convolve_range(const K* a, int n, const K* b, int m, int lo, int hi, K* out) {
  n= std::min(n, hi), m= std::min(m, hi);  // hi 次以上の項は積の [lo, hi) に入らない
  if constexpr (static_ntt_mod<K>::value) {
   // 巡回の長さは max(hi, n + m - 1 - lo) 以上でよい (折り返した項が [lo, hi) に入らない)。
   const int need= std::max(hi, n + m - 1 - lo);
   int l= 64;
   while (l < need) l<<= 1;
   if (std::min(n, m) >= 60 && (K::mod() - 1) % unsigned(l) == 0) return Impl::convolve(a, n, b, m, lo, hi, l, out);
  }
  Naive::convolve_range(a, n, b, m, lo, hi, out);
 }

 // a[0..n) を 1 点ごとの値に替える。n は 2 の冪で、P - 1 を割る。
 template <unsigned P> requires ntt_friendly<P> static void dft(ZMod<P>* a, int n) { check<P>(n, 1), Impl::template dft<false>(a, n); }
 // dft の逆。1 / n も掛ける。
 template <unsigned P> requires ntt_friendly<P> static void idft(ZMod<P>* a, int n) { check<P>(n, 1), Impl::template dft<true>(a, n); }

 // 以下、長さ l の巡回の積 (mod x^l - 1) を、変換と積と逆変換に分けて回す。l は 2 の冪で、16 以上 (graeffe と graeffe_up は 128 以上)、P - 1 を割る。
 // a[0..l) を変換に替える。
 // pad に 2 の冪を渡すと、添字の bit pad が立つ所は 0 だとして (呼ぶ側が 0 を入れておく)、その bit より上の桁の段の計算を半分にする。pad = l / 2 のときは後ろ半分を読まないので、0 を入れなくてよい。
 // inverse の pad は、添字の bit pad が立つ所が要らないという印で、そこの中身は不定になる。
 template <unsigned P> requires ntt_friendly<P> static void forward(ZMod<P>* a, int l, int pad= 0) { check<P>(l, 16), Impl::template walk<false>(a, l, pad); }
 // 積の変換を係数に戻す。渡してよいのは mul、graeffe、graeffe_up の結果と、その和だけ (forward の結果をそのまま渡しても元に戻らない)。
 template <unsigned P> requires ntt_friendly<P> static void inverse(ZMod<P>* a, int l, int pad= 0) { check<P>(l, 16), Impl::template walk<true>(a, l, pad); }
 // dst = a b。add なら dst += a b。dst は a や b と同じでもよい。
 template <bool add= false, unsigned P> requires ntt_friendly<P> static void mul(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l) { check<P>(l, 16), Impl::template mul<add>(dst, a, b, l); }
 // a (係数) を、a b (mod x^l - 1) の係数に替える。b は変換。forward、mul、inverse を続けて呼ぶのと同じだが、区画ごとに 3 つを済ませるので、キャッシュに載らない長さで速い。zero は forward の、drop は inverse の pad。
 template <unsigned P> requires ntt_friendly<P> static void times(ZMod<P>* a, const ZMod<P>* b, int l, int zero= 0, int drop= 0) {
  const ZMod<P>* self= a;
  check<P>(l, 16), Impl::template product<true>(a, &self, &b, 1, l, zero, drop);
 }
 // dst を、a b (mod x^l - 1) の係数にする。a と b は変換。mul、inverse を続けて呼ぶのと同じで、drop は inverse の pad。
 template <unsigned P> requires ntt_friendly<P> static void product(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l, int drop= 0) { product_sum(dst, &a, &b, 1, l, drop); }
 // dst を、a[0] b[0] + a[1] b[1] + ... (terms 組、mod x^l - 1) の係数にする。dst は a[0] や b[0] と同じでもよいが、ほかとは重ならないこと。
 template <unsigned P> requires ntt_friendly<P> static void product_sum(ZMod<P>* dst, const ZMod<P>* const* a, const ZMod<P>* const* b, int terms, int l, int drop= 0) { check<P>(l, 16), Impl::template product<false>(dst, a, b, terms, l, 0, drop); }
 // a(x) b(-x) から次数の偶奇が par の項だけを取り、x^par で割って x^2 を x に替えたもの。a と b は長さ l、dst は長さ l / 2 の変換で、dst は a や b と同じでもよい。
 template <int par, unsigned P> requires ntt_friendly<P> static void graeffe(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l) { check<P>(l, 128), Impl::template graeffe<par>(dst, a, b, l); }
 // dst(x) = p(x^2) q(-x)。p は長さ l / 2、q と dst は長さ l の変換で、dst は q と同じでもよい。
 template <unsigned P> requires ntt_friendly<P> static void graeffe_up(ZMod<P>* dst, const ZMod<P>* p, const ZMod<P>* q, int l) { check<P>(l, 128), Impl::graeffe_up(dst, p, q, l); }
private:
 template <unsigned P> static void check([[maybe_unused]] int l, [[maybe_unused]] int least) { assert(l >= least && (l & (l - 1)) == 0 && (P - 1) % unsigned(l) == 0); }
};

// 既定の核の型。核のヘッダが ntt_friendly な ZMod<P> の特殊化を置く。核を include していないと、
// typename default_ntt<Z>::type を引くところで、不完全な型のエラーになる。
template <class K> struct default_ntt;
}  // namespace ntt_internal
