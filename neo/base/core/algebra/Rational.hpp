#pragma once
#include <limits>
#include <sstream>
#include <string>
#include <string_view>
#include <type_traits>
#include "neo/base/core/nt/gcd.hpp"
// 分数 num / den の型。Int は整数型で、作るときに den > 0 へそろえる。den = 0 は ±∞ として扱う。
// reduction = true なら、作るときと + - * / のたびに約分し、比較は約分済みの値で行う (den が負のままの値も同じ値として扱う)。
// reduction = false なら約分しないので、式の途中の値の大きさを自分で見積もって使う (128 bit の Int で、途中の積が 128 bit に収まる形など)。
// 今の Library の Rational と同じ口。約分の gcd は neo/base/core/nt/gcd.hpp のものを使う。
namespace rational_internal {
// 64 bit より広い Int (__int128 など) の gcd (Euclid)。gcd.hpp の gcd は 64 bit までの型しか受けない。
template <class Int> constexpr Int gcd_wide(Int a, Int b) {
 using U= std::make_unsigned_t<Int>;
 U x= a < 0 ? U(0) - U(a) : U(a), y= b < 0 ? U(0) - U(b) : U(b);
 while(y) {
  const U t= x % y;
  x= y, y= t;
 }
 return Int(x);
}
template <class Int> constexpr Int gcd_any(Int a, Int b) {
 if constexpr(sizeof(Int) <= 8) return gcd(a, b);
 else return gcd_wide(a, b);
}
// make_unsigned が自分自身でなければ符号つき (std の is_signed は -std=c++20 で __int128 を符号なしと見るため)。
template <class Int> constexpr bool is_signed_int_v= !std::is_same_v<std::make_unsigned_t<Int>, Int>;
// 整数の文字列から。符号 ('+' と '-') を受け、最初の数字でない文字で止まり、i をその位置にする。
template <class Int> constexpr Int parse_int(std::string_view s, std::size_t& i) {
 using U= std::make_unsigned_t<Int>;
 bool neg= false;
 if (i < s.size() && (s[i] == '-' || s[i] == '+')) neg= s[i] == '-', ++i;
 U v= 0;
 for (; i < s.size() && s[i] >= '0' && s[i] <= '9'; ++i) v= U(v * 10 + unsigned(s[i] - '0'));
 return Int(neg ? U(0) - v : v);
}
// 整数を 10 進で out の後ろに書き足す。std::to_string は __int128 を受けないので自前で書く。
template <class Int> void append_int(std::string& out, Int x) {
 using U= std::make_unsigned_t<Int>;
 U u= U(x);
 if constexpr(is_signed_int_v<Int>) {
  if(x < 0) {
   out.push_back('-');
   u= U(0) - U(x);
  }
 }
 char buf[64];
 int n= 0;
 do {
  buf[n++]= char('0' + int(u % 10));
  u/= 10;
 } while(u);
 while(n) out.push_back(buf[--n]);
}
}
template <class Int, bool reduction= true> struct Rational {
 Int num, den;
 [[gnu::always_inline]] constexpr Rational(): num(0), den(1) {}
 [[gnu::always_inline]] constexpr Rational(Int n, Int d= 1): num(n), den(d) {
  if(den < 0) {
   num= -num;
   den= -den;
  }
  if constexpr(reduction) reduce(num, den);
 }
 constexpr Rational(const std::string& str) {
  const auto it= str.find("/");
  if(it == std::string::npos) {
   num= std::stoi(str);
   den= 1;
  } else {
   num= std::stoi(str.substr(0, it));
   den= std::stoi(str.substr(it + 1));
  }
  if constexpr(reduction) reduce(num, den);
 }
 // "n" か "n/d" の文字列から。文字列のコンストラクタと同じく、Int の範囲で読み、reduction なら約分する。
 static constexpr Rational read(std::string_view s) {
  Rational ret;
  std::size_t i= 0;
  ret.num= rational_internal::parse_int<Int>(s, i);
  if(i < s.size() && s[i] == '/') {
   ++i;
   ret.den= rational_internal::parse_int<Int>(s, i);
  } else ret.den= 1;
  if constexpr(reduction) reduce(ret.num, ret.den);
  return ret;
 }
 // to_string と同じ形 (num、den != 1 なら "/" と den。num = 0 なら "0") で out の後ろに書き足す。
 void write(std::string& out) const {
  if(!num) {
   out.push_back('0');
   return;
  }
  rational_internal::append_int(out, num);
  if(den != 1) {
   out.push_back('/');
   rational_internal::append_int(out, den);
  }
 }
 [[gnu::always_inline]] static constexpr void reduce(Int& a, Int& b) {
  const Int g= rational_internal::gcd_any(a, b);
  a/= g;
  b/= g;
 }
 // 約分も符号のそろえもしないで作る。式の途中で約分を後回しにするときに使う。
 [[gnu::always_inline]] static constexpr Rational raw(Int n, Int d) {
  Rational ret;
  ret.num= n;
  ret.den= d;
  return ret;
 }
 [[gnu::always_inline]] constexpr Rational operator-() const { return raw(-num, den); }
 [[gnu::always_inline]] constexpr Rational operator+(const Rational& r) const { return Rational(num * r.den + den * r.num, den * r.den); }
 [[gnu::always_inline]] constexpr Rational operator-(const Rational& r) const { return Rational(num * r.den - den * r.num, den * r.den); }
 // 積と商は、割る前に斜めに約分してから掛ける (途中の値が小さく収まる)。
 [[gnu::always_inline]] constexpr Rational operator*(const Rational& r) const {
  if constexpr(reduction) {
   Int ln= num, ld= den, rn= r.num, rd= r.den;
   reduce(ln, rd);
   reduce(rn, ld);
   return raw(ln * rn, ld * rd);
  } else return Rational(num * r.num, den * r.den);
 }
 [[gnu::always_inline]] constexpr Rational operator/(const Rational& r) const {
  if constexpr(reduction) {
   Int ln= num, ld= den, rn= r.num, rd= r.den;
   if(rn < 0) {
    rd= -rd;
    rn= -rn;
   }
   reduce(ln, rn);
   reduce(rd, ld);
   return raw(ln * rd, ld * rn);
  } else return Rational(num * r.den, den * r.num);
 }
 [[gnu::always_inline]] Rational& operator+=(const Rational& r) { return *this= *this + r; }
 [[gnu::always_inline]] Rational& operator-=(const Rational& r) { return *this= *this - r; }
 [[gnu::always_inline]] Rational& operator*=(const Rational& r) { return *this= *this * r; }
 [[gnu::always_inline]] Rational& operator/=(const Rational& r) { return *this= *this / r; }
 [[gnu::always_inline]] constexpr bool operator==(const Rational& r) const {
  if constexpr(reduction) {
   using U= std::make_unsigned_t<Int>;
   auto absu= [](Int x) { return x < 0 ? U(0) - U(x) : U(x); };
   if(den == 0 || r.den == 0) return den == 0 && r.den == 0 && ((num < 0) == (r.num < 0));
   if(num == 0 || r.num == 0) return num == 0 && r.num == 0 && absu(den) == absu(r.den);
   if(((num < 0) != (den < 0)) != ((r.num < 0) != (r.den < 0))) return false;
   return absu(num) == absu(r.num) && absu(den) == absu(r.den);
  } else return den == 0 && r.den == 0 ? num * r.num > 0 : num * r.den == den * r.num;
 }
 [[gnu::always_inline]] constexpr bool operator!=(const Rational& r) const { return !(*this == r); }
 // den = 0 の ±∞ も含めて大小を比べる。∞ どうしは num の符号で比べる。
 [[gnu::always_inline]] constexpr bool operator<(const Rational& r) const {
  if(den == 0 && r.den == 0) return num < 0 && r.num >= 0;
  else if(den == 0) return num < 0;
  else if(r.den == 0) return r.num > 0;
  else if((den < 0) != (r.den < 0)) return num * r.den > den * r.num;
  else return num * r.den < den * r.num;
 }
 [[gnu::always_inline]] constexpr bool operator>(const Rational& r) const { return r < *this; }
 [[gnu::always_inline]] constexpr bool operator<=(const Rational& r) const { return !(r < *this); }
 [[gnu::always_inline]] constexpr bool operator>=(const Rational& r) const { return !(*this < r); }
 [[gnu::always_inline]] constexpr explicit operator bool() const { return num != 0; }
 [[gnu::always_inline]] constexpr long double to_fp() const { return (long double)num / den; }
 constexpr explicit operator long double() const { return to_fp(); }
 constexpr explicit operator double() const { return to_fp(); }
 constexpr explicit operator float() const { return to_fp(); }
 [[gnu::always_inline]] constexpr Int floor() const {
  const Int q= num / den, r= num % den;
  return r != 0 && ((r < 0) != (den < 0)) ? q - 1 : q;
 }
 [[gnu::always_inline]] constexpr Int ceil() const {
  const Int q= num / den, r= num % den;
  return r != 0 && ((r < 0) == (den < 0)) ? q + 1 : q;
 }
 [[gnu::always_inline]] constexpr Rational abs() const {
  Int n= num, d= den;
  if(d < 0) n= -n, d= -d;
  if(n < 0) n= -n;
  return raw(n, d);
 }
 constexpr friend Int floor(const Rational& r) { return r.floor(); }
 constexpr friend Int ceil(const Rational& r) { return r.ceil(); }
 constexpr friend Rational abs(const Rational& r) { return r.abs(); }
 std::string to_string() const {
  std::string s;
  write(s);
  return s;
 }
 friend std::istream& operator>>(std::istream& is, Rational& r) {
  std::string s;
  if(is >> s; s != "") r= read(s);
  return is;
 }
 friend std::ostream& operator<<(std::ostream& os, const Rational& r) {
  std::string s;
  r.write(s);
  return os << s;
 }
};
// 1/0 を最大、1/INT_MAX を最小 (0 のすぐ上)、-1/0 を最小の下として持つ。有理数には最大も最小も無いので、
// 番兵としての値だけを置く。
template <class Int, bool reduction> struct std::numeric_limits<Rational<Int, reduction>> {
 static constexpr Rational<Int, reduction> max() noexcept { return Rational<Int, reduction>(1, 0); }
 static constexpr Rational<Int, reduction> min() noexcept { return Rational<Int, reduction>(1, std::numeric_limits<Int>::max()); }
 static constexpr Rational<Int, reduction> lowest() noexcept { return Rational<Int, reduction>(-1, 0); }
};
