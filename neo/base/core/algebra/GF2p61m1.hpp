#pragma once
#include <cassert>
#include <iostream>
#include <string>
#include <string_view>
#include <type_traits>
// 法が 2^61 - 1 の素体。ローリングハッシュと乱択用。法はメルセンヌ素数 2^61 - 1 で、2^61 ≡ 1 (mod M) なので、
// 積の 128 bit の t を t = hi 2^61 + lo と分けると t ≡ hi + lo (mod M) になり、hi + lo < 2^62 なので引くのは 1 回で済む。
// 値は 0 以上 M 未満に正規化して持つので、== はそのままの比較になり、ハッシュの鍵にも使える。
// 法が 1 語の定数なので、ZMod<M> と違って掛け算のたびに法を読まない。足し算と引き算は 2M 未満で計算して 1 回直す。
// C++20 以上は要らない。
namespace gf2p61m1_internal {
using u64= unsigned long long;
using u128= unsigned __int128;
using i128= __int128;
inline constexpr u64 MOD= (u64(1) << 61) - 1;
// 2^61 で折って [0, M) にする。u64 の入力は 2 回の折り返しで M か M + 1 まで下がる。
constexpr u64 fold(u64 n) {
 u64 r= (n & MOD) + (n >> 61);
 r= (r & MOD) + (r >> 61);
 return r >= MOD ? r - MOD : r;
}
// a と b は M 未満。積の hi は 2^61 - 4 以下なので、hi + lo は 2M 未満で、引くのは 1 回で済む。
constexpr u64 mul(u64 a, u64 b) {
 const u128 t= u128(a) * b;
 const u64 r= u64(t >> 61) + u64(t & MOD);
 return r >= MOD ? r - MOD : r;
}
}  // namespace gf2p61m1_internal
class GF2p61m1 {
 using u64= gf2p61m1_internal::u64;
 using u128= gf2p61m1_internal::u128;
 using i128= gf2p61m1_internal::i128;
 static constexpr u64 M= gf2p61m1_internal::MOD;
 template <class T> static constexpr u64 conv(T n) {
  if constexpr (sizeof(T) > 8) {
   if constexpr (std::is_signed_v<T>) {
    const i128 r= i128(n) % i128(M);
    return u64(r < 0 ? r + M : r);
   } else return u64(u128(n) % M);
  } else if constexpr (std::is_signed_v<T>) {
   const u64 a= n < 0 ? u64(0) - u64(n) : u64(n), r= gf2p61m1_internal::fold(a);
   return n < 0 && r ? M - r : r;
  } else return gf2p61m1_internal::fold(u64(n));
 }
 u64 v;  // M 未満
 public:
 static constexpr u64 mod() { return M; }
 constexpr GF2p61m1(): v(0) {}
 template <class T, std::enable_if_t<std::is_integral_v<T>, int> = 0> constexpr GF2p61m1(T n): v(conv(n)) {}
 constexpr u64 val() const { return v; }
 [[gnu::always_inline]] constexpr GF2p61m1& operator+=(GF2p61m1 r) { return v+= r.v, v= v >= M ? v - M : v, *this; }
 // 引いた結果が負なら u64 では上の bit が立つ (どちらの値も 2^61 未満なので、その他の bit は立たない)。
 [[gnu::always_inline]] constexpr GF2p61m1& operator-=(GF2p61m1 r) { return v-= r.v, v= v >> 63 ? v + M : v, *this; }
 [[gnu::always_inline]] constexpr GF2p61m1& operator*=(GF2p61m1 r) { return v= gf2p61m1_internal::mul(v, r.v), *this; }
 [[gnu::always_inline]] constexpr GF2p61m1& operator/=(GF2p61m1 r) { return *this*= r.inv(); }
 [[gnu::always_inline]] constexpr GF2p61m1 operator-() const { return GF2p61m1() - *this; }
 friend constexpr GF2p61m1 operator+(GF2p61m1 l, GF2p61m1 r) { return l+= r; }
 friend constexpr GF2p61m1 operator-(GF2p61m1 l, GF2p61m1 r) { return l-= r; }
 friend constexpr GF2p61m1 operator*(GF2p61m1 l, GF2p61m1 r) { return l*= r; }
 friend constexpr GF2p61m1 operator/(GF2p61m1 l, GF2p61m1 r) { return l/= r; }
 friend constexpr bool operator==(GF2p61m1 l, GF2p61m1 r) { return l.v == r.v; }
 friend constexpr bool operator!=(GF2p61m1 l, GF2p61m1 r) { return l.v != r.v; }
 constexpr GF2p61m1 pow(u64 e) const {
  GF2p61m1 r= 1, b= *this;
  for(; e; e>>= 1, b*= b)
   if(e & 1) r*= b;
  return r;
 }
 // フェルマーの小定理で a^(M-2) を返す。M は素数なので、0 以外で逆元になる。0 で呼ぶと assert で止まる。
 constexpr GF2p61m1 inv() const {
  assert(v != 0);
  return pow(M - 2);
 }
 // 10 進のトークンを、桁ごとに法で畳んで読む。符号も受け、10 万桁の数もそのまま読める。
 // 文字の形は stream の入出力と同じ 10 進で、Scanner と Printer もこれを呼ぶ。
 static GF2p61m1 read(std::string_view s) {
  std::size_t i= 0;
  bool neg= false;
  for(; i < s.size() && (s[i] == '-' || s[i] == '+'); ++i) neg^= s[i] == '-';
  u64 r= 0;
  for(; i < s.size() && s[i] >= '0' && s[i] <= '9'; ++i) {
   // r * 10 + 桁は 2^65 未満なので、61 bit で折ってから fold に渡す。
   const u128 t= u128(r) * 10 + u64(s[i] - '0');
   r= gf2p61m1_internal::fold(u64(t & M) + u64(t >> 61));
  }
  return GF2p61m1(neg && r ? M - r : r);
 }
 // val() を 10 進で out の後ろに書き足す。
 void write(std::string& out) const {
  char buf[24];
  u64 x= v;
  int n= 0;
  while(x >= 10) buf[n++]= char('0' + x % 10), x/= 10;
  buf[n++]= char('0' + x);
  while(n) out.push_back(buf[--n]);
 }
 // stream の << と >> は、中の整数の stream の入出力をそのまま使う。
 // 基数の指定 (std::hex など) と、読めないときの失敗の印が、整数と同じになるようにするため。
 // read と write は Scanner と Printer のための口で、10 進だけを扱う。
 friend std::ostream& operator<<(std::ostream& os, GF2p61m1 r) { return os << r.val(); }
 friend std::istream& operator>>(std::istream& is, GF2p61m1& r) {
  long long n;
  is >> n, r= GF2p61m1(n);
  return is;
 }
};
