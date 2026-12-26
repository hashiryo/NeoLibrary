#pragma once
#include <array>
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <utility>
#include "neo/base/core/nt/factors.hpp"
#include "neo/base/core/nt/inv64.hpp"
#include "neo/base/core/nt/is_prime.hpp"
// 素数 p (2 <= p < 2^64) を法とする乗法の位数。
//   OrderFp ord(p);
//   ord(x);              // x^k ≡ 1 (mod p) となる最小の k >= 1。x ≡ 0 なら 0
//   ord.primitive_root();// 位数 p-1 の元を 1 つ (小さい方から探す)
//
// p - 1 を素因数分解し、素数べきの列を 2 つに分けて積を A、B とする。x の位数の、A の側の素因数の部分は x^B の位数、
// B の側は x^A の位数なので、分けるのを素数べき 1 つになるまで繰り返す。x^A と x^B は 2 乗の列を共有して一度に求める。
// 列は A と B の大きいほうが小さくなる所で分ける。累乗の掛け算は合わせて log p 回の 2 倍ほどで、素因数の数にあまりよらない。
// 剰余の掛け算は Montgomery で、p < 2^30 は 32 bit、それより大きければ 64 bit で行う。constexpr で作れる。
namespace order_fp_internal {
using u32= unsigned;
using u64= unsigned long long;
using u128= unsigned __int128;
// 剰余の掛け算。W が 0 なら p < 2^30 で R = 2^32、値は 2p 未満。1 なら p < 2^62 で R = 2^64、値は 2p 未満。2 なら値は p 未満。
struct Mont {
 u64 p, inv, r1, r2;  // inv = p^{-1} mod 2^64、r1 = R mod p、r2 = R^2 mod p。p は奇数
 constexpr explicit Mont(u64 p): p(p), inv(inv64_internal::inv64(p)), r1(0), r2(0) {
  r1= p < (1ull << 30) ? (1ull << 32) % p : (u64)(((u128)1 << 64) % p);
  r2= (u64)((u128)r1 * r1 % p);
 }
 template <int W> using word= std::conditional_t<W == 0, u32, u64>;
 template <int W> [[gnu::always_inline]] constexpr word<W> mul(word<W> a, word<W> b) const {
  if constexpr(W == 0) {
   const u64 t= (u64)a * b;
   return (u32)(t >> 32) + (u32)p - (u32)((u64)((u32)t * (u32)inv) * p >> 32);
  } else {
   const u128 t= (u128)a * b;
   const u64 hi= (u64)(t >> 64), m= (u64)((u128)((u64)t * inv) * p >> 64);
   if constexpr(W == 1) return hi + p - m;
   else return hi >= m ? hi - m : hi - m + p;
  }
 }
 template <int W> constexpr bool is_one(word<W> a) const { return a == r1 || (W != 2 && a == r1 + p); }
 // (x^a, x^b)。2 乗の列を共有し、掛けるかどうかは分岐にしない。
 template <int W> constexpr std::pair<word<W>, word<W>> pow2(word<W> x, u64 a, u64 b) const {
  using T= word<W>;
  const T one= (T)r1;
  T s= one, t= one;
  for(;; x= mul<W>(x, x)) {
   s= mul<W>(s, one ^ ((one ^ x) & (T(0) - (T)(a & 1)))), t= mul<W>(t, one ^ ((one ^ x) & (T(0) - (T)(b & 1))));
   if(a>>= 1, b>>= 1; !(a | b)) return {s, t};
  }
 }
};
}
class OrderFp {
 using u64= unsigned long long;
 struct Cut {
  u64 a= 1, b= 1;  // 左の列の積と右の列の積
  int m= 0;        // 右の列の始まり
 };
 u64 p_;
 Factors fac_;
 order_fp_internal::Mont mont_;
 std::array<Cut, 16> cut_{};  // 分け方を、先に根、次に左の列、右の列の順に並べたもの。k 番の左は k + 1 番、右は k + (左の長さ) 番
 // fac_ の [l, r) の積
 constexpr u64 prod(int l, int r) const {
  u64 s= 1;
  for(; l < r; ++l)
   for(int i= fac_[l].second; i--;) s*= fac_[l].first;
  return s;
 }
 constexpr void build(int k, int l, int r) {
  if(r - l < 2) return;
  Cut c;
  for(int m= l + 1; m < r; ++m)
   if(const u64 a= prod(l, m), b= prod(m, r); m == l + 1 || (a < b ? b : a) < (c.a < c.b ? c.b : c.a)) c.a= a, c.b= b, c.m= m;
  cut_[k]= c;
  build(k + 1, l, c.m), build(k + c.m - l, c.m, r);
 }
 template <int W> constexpr u64 order(typename order_fp_internal::Mont::word<W> x, int k, int l, int r) const {
  if(r - l > 1) {
   const Cut& c= cut_[k];
   const auto [s, t]= mont_.pow2<W>(x, c.a, c.b);
   return order<W>(t, k + 1, l, c.m) * order<W>(s, k + c.m - l, c.m, r);
  }
  const auto [q, e]= fac_[l];
  u64 ret= 1;
  for(int i= 0; !mont_.is_one<W>(x); x= q == 2 ? mont_.mul<W>(x, x) : mont_.pow2<W>(x, q, 0).first)
   if(ret*= q; ++i == e) break;
  return ret;
 }
 template <int W> constexpr u64 run(u64 x) const {
  using T= typename order_fp_internal::Mont::word<W>;
  return order<W>(mont_.mul<W>((T)x, (T)mont_.r2), 0, 0, (int)fac_.size());
 }
public:
 // p は素数
 constexpr explicit OrderFp(u64 p): p_(p), fac_(p - 1), mont_(p | 1) {
  assert(2 <= p && is_prime(p));
  build(0, 0, (int)fac_.size());
 }
 // p - 1 の素因数分解。今の Library の OrderFp::factors に当たる。
 constexpr const Factors& factors() const { return fac_; }
 // x の位数。x ≡ 0 なら 0、x ≡ 1 なら 1。
 constexpr u64 operator()(u64 x) const {
  if(x%= p_; x < 2) return x;
  if(p_ < (1ull << 30)) return run<0>(x);
  if(p_ < (1ull << 62)) return run<1>(x);
  return run<2>(x);
 }
 // 位数 p - 1 の元を 1 つ返す (小さい方から探す)。p = 2 なら 1。
 constexpr u64 primitive_root() const {
  if(p_ == 2) return 1;
  for(u64 g= 2;; ++g)
   if((*this)(g) == p_ - 1) return g;
 }
};
