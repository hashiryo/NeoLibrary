#pragma once
// 任意の法 (素数でも合成数でもよい) の畳み込みの核。単独の NTT の核 Kern をいくつかの素数で回し、Garner の方法で法 M の値に戻す。
// 既定の Crt は crt.hpp にあり、このヘッダは核を受ける本体 (CrtEngine<Kern>) だけを置く。スカラーの核で回すときは、
// このヘッダと ntt_scalar.hpp を読んで CrtEngine<NttScalar> と書く。
// 素数の本数は値の上界から選ぶ。上界が素数の積で覆えない大きさは Naive に回す。
// 口はほかの核と同じ convolve_range<ZMod<M>>(a, n, b, m, lo, hi, out)。K は ZMod (M は素数でも合成数でもよい)。
// ほかの道具が部品として使う口もある。each は素数ごとに呼び、conv_at は 1 つの素数の下で畳み込み、garner は素数ごとの剰余を
// mod M の値に戻す (Hurwitz 級数環の積が使う)。crt_internal::mixed_radix は剰余を混合基数の桁に直して渡す (多倍長の積と mod 2^64 が使う)。
// 素数は 2^20 以上の 2 冪を p - 1 が持つ、2^30 未満のもの。2 の指数の大きい順に並べる (長さ len の畳み込みに使える
// 素数が先頭からの本数になる)。2^20 までの長さを約束する。
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/naive.hpp"
#include "neo/base/core/util/alloc.hpp"

namespace crt_internal {
using u32= unsigned;
using u64= unsigned long long;
using u128= unsigned __int128;

// 2^23, 2^22, 2^21, 2^20 の 2 冪を (p - 1) が持つ素数。同じ 2 の指数の中では大きい順。
constexpr int MAX_PRIMES= 12;
constexpr u32 PRIMES[MAX_PRIMES]= {
 998244353,  897581057,  880803841,   // 2^23
 985661441,  943718401,  935329793,   // 2^22
 1012924417, 1004535809, 975175681,   // 2^21
 1053818881, 1051721729, 1045430273,  // 2^20
};
constexpr int CAP_BITS[MAX_PRIMES]= {23, 23, 23, 22, 22, 22, 21, 21, 21, 20, 20, 20};

constexpr u64 pow_mod_c(u64 a, u64 e, u64 p) {
 u64 r= 1;
 while (e) {
  if (e & 1) r= r * a % p;
  a= a * a % p, e>>= 1;
 }
 return r;
}

// 6 本の u64 の桁で 384 bit までの非負整数を持つ。値の上界の比較にだけ使う。
// 桁あふれしたら飽和させ (すべての桁を ~0 にする)、どの素数の積よりも大きい扱いにする。
struct Big {
 u64 w[6];
 constexpr Big(u64 v= 0): w{v, 0, 0, 0, 0, 0} {}
 constexpr void mul_small(u64 m) {
  u64 carry= 0;
  for (int i= 0; i < 6; ++i) {
   const u128 t= u128(w[i]) * m + carry;
   w[i]= u64(t), carry= u64(t >> 64);
  }
  if (carry) w[0]= w[1]= w[2]= w[3]= w[4]= w[5]= ~0ull;
 }
 constexpr int cmp(const Big& o) const {
  for (int i= 5; i >= 0; --i)
   if (w[i] != o.w[i]) return w[i] < o.w[i] ? -1 : 1;
  return 0;
 }
};

// 先頭 t 本の素数の積の表。値は 2^360 未満なので 6 桁に収まる。
struct PrefixTable {
 Big pre[MAX_PRIMES + 1];
 constexpr PrefixTable(): pre{} {
  pre[0]= Big(1);
  for (int t= 0; t < MAX_PRIMES; ++t) pre[t + 1]= pre[t], pre[t + 1].mul_small(PRIMES[t]);
 }
};
inline constexpr PrefixTable PT= PrefixTable();

// x c mod q を、前計算した商 cq = floor(c 2^32 / q) で求める (Shoup の方法)。x < 2^32、c < q < 2^30 で、結果は 2q 未満。
constexpr u32 shoup_quot(u32 c, u32 q) { return u32((u64(c) << 32) / q); }
constexpr u32 shoup_mul(u32 x, u32 c, u32 cq, u32 q) { return x * c - u32((u64(x) * cq) >> 32) * q; }

// Garner の定数。W_t = q_0 ... q_{t-1} として、c[t][s] = W_s W_t^{-1} mod q_t (s < t) と、その商 cq。
struct GarnerTable {
 u32 c[MAX_PRIMES][MAX_PRIMES], cq[MAX_PRIMES][MAX_PRIMES];
 constexpr GarnerTable(): c{}, cq{} {
  for (int t= 1; t < MAX_PRIMES; ++t) {
   const u64 q= PRIMES[t];
   u64 w[MAX_PRIMES]= {1};
   for (int s= 0; s < t; ++s) w[s + 1]= w[s] * PRIMES[s] % q;
   const u64 iw= pow_mod_c(w[t], q - 2, q);
   for (int s= 0; s < t; ++s) c[t][s]= u32(w[s] * iw % q), cq[t][s]= shoup_quot(c[t][s], u32(q));
  }
 }
};
inline constexpr GarnerTable GT= GarnerTable();

// 剰余の行。どの要素も使う前に書くので 0 で埋めず、大きいときは huge page に載せる。
using Row= std::vector<u32, alloc_internal::AllocNoInit<u32>>;

// 1 塊の要素数。GCC の -O2 は、長さが定数の繰り返しだけをベクトルにする。12 行でも L1 に収まる。
constexpr int BLOCK= 128;

// out[i] = f(a[i]) (0 <= i < n)。
template <class T, class F> void map_row(const T* __restrict a, int n, u32* __restrict out, F f) {
 int i= 0;
 for (; i + BLOCK <= n; i+= BLOCK)
  for (int j= 0; j < BLOCK; ++j) out[i + j]= f(a[i + j]);
 for (; i < n; ++i) out[i]= f(a[i]);
}
// y[i] <- (y[i] - x[i]) c mod q (0 <= i < BLOCK)。x と y は 2q 未満で受けて、y を 2q 未満で返す。
inline void sub_then_mul(u32* __restrict y, const u32* __restrict x, u32 c, u32 cq, u32 q) {
 for (int i= 0; i < BLOCK; ++i) y[i]= shoup_mul(y[i] + 2 * q - x[i], c, cq, q);
}
// y[i] <- y[i] - x[i] c mod q (0 <= i < BLOCK)。y は 2q 未満で受けて 2q 未満で返す。x は u32 の範囲で何でもよい。
inline void sub_mul(u32* __restrict y, const u32* __restrict x, u32 c, u32 cq, u32 q) {
 for (int i= 0; i < BLOCK; ++i) {
  const u32 t= y[i] + 2 * q - shoup_mul(x[i], c, cq, q);
  y[i]= std::min(t, t - 2 * q);
 }
}
// 1 塊の剰余 c[t][i] ≡ x_i mod q_t (2 q_t 未満) を、混合基数の桁 x_i = Σ_t c[t][i] W_t (c[t][i] < q_t) に直す。
// c_t = r_t W_t^{-1} - Σ_{s<t} c_s W_s W_t^{-1} mod q_t。s = 0 の項は r_t とまとめて掛ける (c_0 < q_0 < 2 q_t)。
inline void to_digits(u32 (*c)[BLOCK], int cnt) {
 for (int t= 0; t < cnt; ++t) {
  const u32 q= PRIMES[t];
  if (t > 0) sub_then_mul(c[t], c[0], GT.c[t][0], GT.cq[t][0], q);
  for (int s= 1; s < t; ++s) sub_mul(c[t], c[s], GT.c[t][s], GT.cq[t][s], q);
  for (int i= 0; i < BLOCK; ++i) c[t][i]= std::min(c[t][i], c[t][i] - q);
 }
}
// 行 t に x_k ≡ r[t * stride + k] mod q_t を持つ表を、塊ごとに桁に直して f(c, k, len) に渡す (x_{k+i} の桁が c[t][i]、0 <= i < len)。
// x_k は先頭 cnt 本の素数の積未満。c は BLOCK 個の行で、len より後ろは読んでも書いてもよい (中身は不定)。
template <class F> void mixed_radix(const u32* r, std::size_t stride, int cnt, int size, F f) {
 alignas(64) u32 c[MAX_PRIMES][BLOCK]= {};
 for (int k= 0; k < size; k+= BLOCK) {
  const int len= std::min(BLOCK, size - k);
  for (int t= 0; t < cnt; ++t) std::copy(r + std::size_t(t) * stride + k, r + std::size_t(t) * stride + k + len, c[t]);
  to_digits(c, cnt);
  f(c, k, len);
 }
}

// 長さ len の畳み込み (NTT の長さは len 以上の 2 冪) に使える、先頭からの素数の本数。
constexpr int usable(int len) {
 int l= 1;
 while (l < len) l<<= 1;
 int t= 0;
 while (t < MAX_PRIMES && (1 << CAP_BITS[t]) >= l) ++t;
 return t;
}
}  // namespace crt_internal

// Kern は単独の NTT の核 (convolve_range<K> を持つ)。
template <class Kern> struct CrtEngine {
 using u32= crt_internal::u32;
 using kernel= Kern;
 static constexpr int max_primes= crt_internal::MAX_PRIMES;
 static constexpr u32 prime(int t) { return crt_internal::PRIMES[t]; }

 // 値の上界 bound_len^(1 + k) * M^2 (< 2^384) を覆うのに要る、長さ sz の畳み込みに使える素数の本数。
 // 覆えなければ 0。k = 0 は全体の畳み込み (上界 min(n, m) M^2)、k = |S| は Hurwitz 級数環の積。
 static int count_for(int bound_len, int sz, int k, u32 M) {
  using namespace crt_internal;
  using crt_internal::u64, crt_internal::Big;  // 利用者が先に書いた同じ名前の別名や型と、あいまいにしない
  Big b(1);
  for (int i= 0; i <= k; ++i) b.mul_small(u64(bound_len));
  b.mul_small(M), b.mul_small(M);
  const int use= usable(sz);
  for (int t= 1; t <= use; ++t)
   if (b.cmp(PT.pre[t]) < 0) return t;
  return 0;
 }

 // 素数 P の下での積。out[k - lo] ≡ Σ_{i+j=k} a[i] b[j] mod P (lo <= k < hi)。a と b の値は 2P 未満で、書く値も 2P 未満
 // (ZMod<P> の値の持ち方と同じ)。どの素数でも 2P > 2^30 なので、2^30 未満の値はそのまま渡せる。
 template <u32 P> static void conv_at(const u32* a, int n, const u32* b, int m, int lo, int hi, u32* out) {
  using Z= ZMod<P>;
  static_assert(sizeof(Z) == sizeof(u32) && alignof(Z) == alignof(u32), "ZMod を u32 の列として渡す");
  Kern::template convolve_range<Z>(reinterpret_cast<const Z*>(a), n, reinterpret_cast<const Z*>(b), m, lo, hi, reinterpret_cast<Z*>(out));
 }
 // 先頭 cnt 本の素数それぞれで f<T, P>() を呼ぶ (T は番号、P は素数)。cnt <= CAP で、CAP 本ぶんだけが実体になる。
 template <int CAP= max_primes, class F> static void each(int cnt, F&& f) {
  assert(0 <= cnt && cnt <= CAP);
  [&]<int... T>(std::integer_sequence<int, T...>) { ((T < cnt ? f.template operator()<T, prime(T)>() : void()), ...); }(std::make_integer_sequence<int, CAP>());
 }
 // 行 t に x_k ≡ r[t * stride + k] mod prime(t) を持つ表から、x_k mod M を out[k] に書く (0 <= k < size)。
 // x_k は先頭 cnt 本の素数の積未満の一意な値。r の値は 2 prime(t) 未満、書く値は 2M 未満 (ZMod の値の持ち方と同じ)。
 static void garner(const u32* r, std::size_t stride, int cnt, int size, u32 M, u32* out) {
  using namespace crt_internal;
  using crt_internal::u64;
  u32 w[MAX_PRIMES], wq[MAX_PRIMES];  // -W_t mod M と商
  u64 v= 1 % M;
  for (int t= 0; t < cnt; ++t) w[t]= v ? M - u32(v) : 0, wq[t]= shoup_quot(w[t], M), v= v * PRIMES[t] % M;
  mixed_radix(r, stride, cnt, size, [&](const u32 (*c)[BLOCK], int k, int len) {
   u32 acc[BLOCK]= {};
   for (int t= 0; t < cnt; ++t) sub_mul(acc, c[t], w[t], wq[t], M);
   std::copy(acc, acc + len, out + k);
  });
 }

 // out[k - lo] = Σ_{i+j=k} a[i] b[j] (lo <= k < hi)。n >= 1、m >= 1、0 <= lo < hi <= n + m - 1。
 template <class K> static void convolve_range(const K* a, int n, const K* b, int m, int lo, int hi, K* out) {
  static_assert(is_zmod_v<K>, "Crt は ZMod の係数だけ");
  static_assert(sizeof(K) == sizeof(u32) && alignof(K) == alignof(u32), "ZMod を u32 の列として読み書きする");
  using namespace crt_internal;
  constexpr int CAP= 3;  // M < 2^30 なら、min(n, m) M^2 は 3 本の積で足りる
  const u32 M= K::mod();
  const int cnt= std::min(n, m) < 60 ? 0 : count_for(std::min(n, m), std::max(hi, n + m - 1 - lo), 0, M);
  if (cnt == 0 || cnt > CAP) {
   Naive::convolve_range(a, n, b, m, lo, hi, out);
   return;
  }
  const bool square= a == b && n == m;
  const std::size_t size= std::size_t(hi - lo);
  Row xa(n), xb(square ? 0 : m), rs(size * cnt);
  const auto val= [=](u32 x) { return std::min(x, x - M); };
  map_row(reinterpret_cast<const u32*>(a), n, xa.data(), val);
  if (!square) map_row(reinterpret_cast<const u32*>(b), m, xb.data(), val);
  each<CAP>(cnt, [&]<int T, u32 P>() { conv_at<P>(xa.data(), n, square ? xa.data() : xb.data(), m, lo, hi, rs.data() + size * T); });
  garner(rs.data(), size, cnt, hi - lo, M, reinterpret_cast<u32*>(out));
 }
};
