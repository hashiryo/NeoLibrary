#pragma once
// 出力を速く書く道具。std::string に溜めて、64 KiB を超えたら fwrite で流す。
// out << x、out.print(a, b, c) (空白で区切って最後に改行)、out.flush() を使う。
// 破棄のときに flush するが、exit() で終えると破棄が走らず、溜めた分が残るので、そのときは先に flush() すること。
// 書ける型は、整数 (64 bit までと __int128)、char、const char*、std::string、std::string_view、浮動小数点数、
// 法を持つ整数の型 (val() を書く)、void write(std::string&) const を持つ型 (BigInt など)。
// 浮動小数点数は、その型で往復して同じ値に戻る最短の桁数の %g で書く (0.1 は "0.1"、1/3 は "0.3333333333333333"、1e15 は "1e+15")。
// printf や std::cout と混ぜると順序が入れ替わるので、混ぜないこと。
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <string_view>
#include <type_traits>
namespace printer_internal {
// 2 桁ずつ表から写して、整数を速く書く。
inline constexpr char digits2[] =
    "00010203040506070809101112131415161718192021222324252627282930313233343536373839"
    "40414243444546474849505152535455565758596061626364656667686970717273747576777879"
    "8081828384858687888990919293949596979899";
// 書き先は 21 byte 以上あけること (64 bit の最小値で 20 文字)。終端の次の位置を返す。
inline char* put_u64(char* p, unsigned long long u) {
 if (u < 10) {
  *p++= char('0' + u);
  return p;
 }
 char tmp[20];
 int len= 0;
 while (u >= 100) {
  const unsigned d= (unsigned)(u % 100);
  u/= 100;
  // 最後に逆順で写すので、下の桁から先に置く。
  tmp[len++]= digits2[2 * d + 1], tmp[len++]= digits2[2 * d];
 }
 if (u >= 10) tmp[len++]= digits2[2 * u + 1], tmp[len++]= digits2[2 * u];
 else tmp[len++]= char('0' + u);
 while (len) *p++= tmp[--len];
 return p;
}
inline char* put_int(char* p, long long x) {
 if (x < 0) {
  *p++= '-';
  return put_u64(p, 0ull - (unsigned long long)x);
 }
 return put_u64(p, (unsigned long long)x);
}
// その型で往復して同じ値に戻る最短の桁数の %g で書く。書いた長さを返す。
inline int format_floating(char* buf, double x) {
 for (int p= 1; p <= 17; ++p) {
  const int n= std::snprintf(buf, 32, "%.*g", p, x);
  if (std::strtod(buf, nullptr) == x) return n;
 }
 return std::snprintf(buf, 32, "%.17g", x);
}
inline int format_floating(char* buf, float x) {
 for (int p= 1; p <= 9; ++p) {
  const int n= std::snprintf(buf, 32, "%.*g", p, double(x));
  if (std::strtof(buf, nullptr) == x) return n;
 }
 return std::snprintf(buf, 32, "%.9g", double(x));
}
inline int format_floating(char* buf, long double x) {
 for (int p= 1; p <= 21; ++p) {
  const int n= std::snprintf(buf, 32, "%.*Lg", p, x);
  if (std::strtold(buf, nullptr) == x) return n;
 }
 return std::snprintf(buf, 32, "%.21Lg", x);
}
// void write(std::string&) const を持つ型。
template <class T> constexpr bool has_write_v= requires(const T& x, std::string& s) { x.write(s); };
// static mod() と val() を持ち、write を持たない型 (ZMod など)。
template <class T, class= void> struct is_modular: std::false_type {};
template <class T> struct is_modular<T, std::void_t<decltype(T::mod()), decltype(std::declval<const T&>().val())>>: std::true_type {};
template <class T> constexpr bool is_modular_v= is_modular<T>::value && !has_write_v<T>;
template <class T> constexpr bool always_false_v= false;
#ifdef __SIZEOF_INT128__
template <class T> constexpr bool is_signed_int_v= std::is_signed_v<T> || std::is_same_v<T, __int128>;
template <class T> constexpr bool is_int128_v= std::is_same_v<T, __int128> || std::is_same_v<T, unsigned __int128>;
#else
template <class T> constexpr bool is_signed_int_v= std::is_signed_v<T>;
template <class T> constexpr bool is_int128_v= false;
#endif
}
// 出力を書く道具。1 つの翻訳単位に 1 つ作り、out << x と out.print(...) で書く。
class Printer {
 public:
  Printer() { buf_.reserve(1 << 12); }
  ~Printer() { flush(); }
  Printer(const Printer&)= delete;
  Printer& operator=(const Printer&)= delete;
  template <class T> Printer& operator<<(const T& x) {
   put(x);
   return *this;
  }
  // 空白で区切って並べ、最後に改行する。
  template <class T, class... Rest> void print(const T& a, const Rest&... rest) {
   put(a);
   ((buf_.push_back(' '), put(rest)), ...);
   buf_.push_back('\n');
  }
  // 溜めた分を fwrite して fflush する。対話の問題では、読む前に呼ぶ。
  void flush() {
   if (!buf_.empty()) std::fwrite(buf_.data(), 1, buf_.size(), stdout), buf_.clear();
   std::fflush(stdout);
  }
 private:
  static constexpr std::size_t FLUSH_SIZE= std::size_t(1) << 16;
  std::string buf_;
  template <class T> void put(const T& x) {
   if (buf_.size() >= FLUSH_SIZE) flush();
   using U= std::remove_cvref_t<T>;
   if constexpr (std::is_same_v<U, char>) {
    buf_.push_back(x);
   } else if constexpr (std::is_same_v<U, char*> || std::is_same_v<U, const char*> || (std::is_array_v<U> && std::is_same_v<std::remove_cv_t<std::remove_extent_t<U>>, char>)) {
    buf_+= x;
   } else if constexpr (std::is_same_v<U, std::string> || std::is_same_v<U, std::string_view>) {
    buf_+= x;
   } else if constexpr (std::is_same_v<U, bool>) {
    buf_.push_back(x ? '1' : '0');
   } else if constexpr (printer_internal::is_int128_v<U> || std::is_integral_v<U>) {
    put_integer(x);
   } else if constexpr (std::is_floating_point_v<U>) {
    put_floating(x);
   } else if constexpr (printer_internal::has_write_v<U>) {
    x.write(buf_);
   } else if constexpr (printer_internal::is_modular_v<U>) {
    put_integer(x.val());
   } else {
    static_assert(printer_internal::always_false_v<U>, "Printer が書けない型");
   }
  }
  template <class T> void put_integer(T x) {
   if constexpr (sizeof(T) <= 8) {
    char tmp[24];
    if constexpr (printer_internal::is_signed_int_v<T>) {
     char* e= printer_internal::put_int(tmp, static_cast<long long>(x));
     buf_.append(tmp, std::size_t(e - tmp));
    } else {
     char* e= printer_internal::put_u64(tmp, static_cast<unsigned long long>(x));
     buf_.append(tmp, std::size_t(e - tmp));
    }
   } else {
    using U= std::make_unsigned_t<T>;
    U u= U(x);
    if constexpr (printer_internal::is_signed_int_v<T>) {
     if (x < 0) {
      buf_.push_back('-');
      u= U(0) - U(x);
     }
    }
    char tmp[48];
    int n= 0;
    do {
     tmp[n++]= char('0' + int(u % 10));
     u/= 10;
    } while (u);
    while (n) buf_.push_back(tmp[--n]);
   }
  }
  template <class T> void put_floating(T x) {
   char tmp[48];
   const int n= printer_internal::format_floating(tmp, x);
   buf_.append(tmp, std::size_t(n));
  }
};
