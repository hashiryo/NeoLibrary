#pragma once
#include <cassert>
#include <iostream>
#include <string>
#include <string_view>
#include <type_traits>
#include "neo/base/core/nt/inv_gcd.hpp"
// 1 <= M < 2^63 の任意の法 (偶数も合成数もよい) の掛け算 mul_mod と累乗 pow_mod、と実行時に法を決める薄い型。
// 法の上限 2^63 は、値どうしの和 (2M - 2) が u64 に収まり、値が i64 にも収まることから来る。
// mul_mod は 128 bit の積を 1 回の割り算で還元する。速さはほぼ効かない場面 (行列の累乗、CRT の合成、乱択) 向けで、
// 速さが要る所では法ごとの部品 (ZMod、Montgomery、Barrett) を使う。
// RuntimeMod64 は ZMod<0> の 64 bit 版で、使う側の形 (演算子、pow、inv、val、mod、read、write) を ZMod にそろえてある。
// 逆元は法と互いに素のときだけ求まり (inv_gcd の拡張ユークリッド)、そうでなければ assert で止まる。
namespace mod64_internal {
using u64= unsigned long long;
using u128= unsigned __int128;
using i128= __int128;
using i64= long long;
}
// a b mod m。a と b は m 以上でもよい。
inline constexpr unsigned long long mul_mod(unsigned long long a, unsigned long long b, unsigned long long m) {
 assert(m >= 1);
 using u128= mod64_internal::u128;
 return (unsigned long long)(u128(a) * b % m);
}
// a^e mod m。0^0 = 1 で、m = 1 ならいつも 0。
inline constexpr unsigned long long pow_mod(unsigned long long a, unsigned long long e, unsigned long long m) {
 assert(m >= 1);
 if(m == 1) return 0;
 a%= m;
 unsigned long long r= 1;
 for(; e; e>>= 1, a= mul_mod(a, a, m))
  if(e & 1) r= mul_mod(r, a, m);
 return r;
}
class RuntimeMod64 {
 using u64= mod64_internal::u64;
 using u128= mod64_internal::u128;
 using i128= mod64_internal::i128;
 using i64= mod64_internal::i64;
 // 法。ZMod<0> と同じく、u32 で持つと配列への書き込みのたびに GCC が読み直すので、u64 で持つ。
 static inline u64 m_= 1;
 u64 v;  // m_ 未満
 template <class T> static constexpr u64 conv(T n) {
  if constexpr (sizeof(T) > 8) {
   if constexpr (std::is_signed_v<T>) {
    const i128 r= i128(n) % i128(m_);
    return u64(r < 0 ? r + i128(m_) : r);
   } else return u64(u128(n) % m_);
  } else if constexpr (std::is_signed_v<T>) {
   const i64 r= i64(n) % i64(m_);
   return u64(r < 0 ? r + i64(m_) : r);
  } else return u64(n) % m_;
 }
 public:
 static constexpr u64 mod() { return m_; }
 // 法を決める。1 <= m < 2^63。それまでに作った値は使えなくなる。
 static void set_mod(u64 m) {
  assert(1 <= m && m < (u64(1) << 63));
  m_= m;
 }
 constexpr RuntimeMod64(): v(0) {}
 template <class T, std::enable_if_t<std::is_integral_v<T>, int> = 0> constexpr RuntimeMod64(T n): v(conv(n)) {}
 // mod() 未満の x を、還元しないでそのまま値にする。畳み込みの核が、法で割った余りを組む所で使う。
 static constexpr RuntimeMod64 raw(u64 x) {
  RuntimeMod64 r;
  r.v= x;
  return r;
 }
 constexpr u64 val() const { return v; }
 [[gnu::always_inline]] constexpr RuntimeMod64& operator+=(RuntimeMod64 r) { return v+= r.v, v= v >= m_ ? v - m_ : v, *this; }
 [[gnu::always_inline]] constexpr RuntimeMod64& operator-=(RuntimeMod64 r) { return v= v < r.v ? v + (m_ - r.v) : v - r.v, *this; }
 [[gnu::always_inline]] constexpr RuntimeMod64& operator*=(RuntimeMod64 r) { return v= mul_mod(v, r.v, m_), *this; }
 [[gnu::always_inline]] constexpr RuntimeMod64& operator/=(RuntimeMod64 r) { return *this*= r.inv(); }
 [[gnu::always_inline]] constexpr RuntimeMod64 operator-() const { return RuntimeMod64() - *this; }
 friend constexpr RuntimeMod64 operator+(RuntimeMod64 l, RuntimeMod64 r) { return l+= r; }
 friend constexpr RuntimeMod64 operator-(RuntimeMod64 l, RuntimeMod64 r) { return l-= r; }
 friend constexpr RuntimeMod64 operator*(RuntimeMod64 l, RuntimeMod64 r) { return l*= r; }
 friend constexpr RuntimeMod64 operator/(RuntimeMod64 l, RuntimeMod64 r) { return l/= r; }
 friend constexpr bool operator==(RuntimeMod64 l, RuntimeMod64 r) { return l.v == r.v; }
 friend constexpr bool operator!=(RuntimeMod64 l, RuntimeMod64 r) { return l.v != r.v; }
 constexpr RuntimeMod64 pow(u64 e) const {
  RuntimeMod64 r(1), b= *this;
  for(; e; e>>= 1, b*= b)
   if(e & 1) r*= b;
  return r;
 }
 // 法と互いに素のときだけ逆元を持つ。互いに素でなければ assert で止まる。
 constexpr RuntimeMod64 inv() const {
  const auto [g, x]= inv_gcd(v, m_);
  assert(g == 1);
  return RuntimeMod64(x);
 }
 // 10 進のトークンを、18 桁ずつ法で畳んで読む。符号も受け、10 万桁の数もそのまま読める。
 // 文字の形は stream の入出力と同じ 10 進で、Scanner と Printer もこれを呼ぶ。
 static RuntimeMod64 read(std::string_view s) {
  std::size_t i= 0;
  bool neg= false;
  for(; i < s.size() && (s[i] == '-' || s[i] == '+'); ++i) neg^= s[i] == '-';
  const u64 m= m_;
  u64 acc= 0, r;
  int cnt= 0;
  for(; i < s.size() && s[i] >= '0' && s[i] <= '9'; ++i) {
   acc= acc * 10 + u64(s[i] - '0');  // 18 桁ずつなので acc * 10 は 2^64 に収まる
   if(++cnt == 18) acc%= m, cnt= 0;
  }
  r= acc % m;
  return RuntimeMod64(neg && r ? m - r : r);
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
 friend std::ostream& operator<<(std::ostream& os, RuntimeMod64 r) { return os << r.val(); }
 friend std::istream& operator>>(std::istream& is, RuntimeMod64& r) {
  long long n;
  is >> n, r= RuntimeMod64(n);
  return is;
 }
};
