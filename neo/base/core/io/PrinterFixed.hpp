#pragma once
// 桁数が決まっている整数を、固定の幅で速く書く Printer。Printer を継承し、out << x や out.print もそのまま使える。
// put_fixed<Digits>(x, sep) は x (Digits 桁) を Digits 桁で書いて sep を続ける。
// put_consecutive<Digits>(first, count, sep) は first から count 個の連続した整数を同じ幅で書く。
// 値の桁数は呼ぶ側が確かめる。Digits は 1 から 20 まで。
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include "neo/base/core/io/Printer.hpp"
namespace printer_fixed_internal {
using u64= unsigned long long;
// 0 以上 10^4 未満の整数を 4 桁で書いた表。先頭の 0 も書く。
alignas(64) inline constexpr std::array<std::array<char, 4>, 10000> DIGITS4= [] {
 std::array<std::array<char, 4>, 10000> t{};
 for(unsigned i= 0; i < 10000; ++i) t[i]= {char('0' + i / 1000), char('0' + i / 100 % 10), char('0' + i / 10 % 10), char('0' + i % 10)};
 return t;
}();
// x (Digits 桁) を p から Digits 文字で書く。p の先は Digits + 4 文字あける。
// 4 文字ずつ写すので、欄の終わりを越えて書いた分は続けて書く欄に上書きされる。
// x が 32 bit に収まる Digits <= 9 では、割り算を 32 bit でする。
template <int Digits, class U> [[gnu::always_inline]] inline void put_digits_u(char* p, U x) {
 static_assert(1 <= Digits && Digits <= 8);
 if constexpr(Digits <= 4) {
  std::memcpy(p, DIGITS4[x].data() + (4 - Digits), 4);
 } else if constexpr(Digits <= 7) {
  std::memcpy(p, DIGITS4[x / 1000].data() + (7 - Digits), 4);
  std::memcpy(p + Digits - 3, DIGITS4[x % 1000].data() + 1, 4);
 } else {
  std::memcpy(p, DIGITS4[x / 10000].data(), 4);
  std::memcpy(p + 4, DIGITS4[x % 10000].data(), 4);
 }
}
template <int Digits> [[gnu::always_inline]] inline void put_digits(char* p, u64 x) {
 static_assert(1 <= Digits && Digits <= 20);
 if constexpr(Digits <= 8) put_digits_u<Digits>(p, unsigned(x));
 else if constexpr(Digits == 9) {
  const unsigned y= unsigned(x);
  put_digits_u<1>(p, y / 100000000u);
  std::memcpy(p + 1, DIGITS4[(y / 10000) % 10000].data(), 4);
  std::memcpy(p + 5, DIGITS4[y % 10000].data(), 4);
 } else {
  constexpr int HI= Digits - 8;
  const unsigned lo= unsigned(x % 100000000ull);
  put_digits<HI>(p, x / 100000000ull);
  std::memcpy(p + HI, DIGITS4[lo / 10000].data(), 4);
  std::memcpy(p + HI + 4, DIGITS4[lo % 10000].data(), 4);
 }
}
// 1000 個の欄に、下 3 桁だけを書いた表。先頭の Digits - 3 桁と区切りは、書くときに重ねる。
template <int Digits> constexpr std::array<std::uint64_t, 125 * (Digits + 1)> make_suffix_tile() {
 constexpr unsigned width= Digits + 1;
 std::array<char, 1000 * width> tile{};
 for(unsigned i= 0; i < 1000; ++i)
  for(unsigned k= 0; k < 3; ++k) tile[i * width + Digits - 3 + k]= DIGITS4[i][1 + k];
 return std::bit_cast<std::array<std::uint64_t, 125 * width>>(tile);
}
template <int Digits> inline constexpr auto SUFFIX_TILE= make_suffix_tile<Digits>();
// prefix * 1000 から prefix * 1000 + 999 までの 1000 個を、Digits 桁ずつ sep で区切って dst に書く。
// 先頭の Digits - 3 桁は 1000 個とも同じなので、8 文字の塊ごとに重ねる印を作って表と重ねる。Digits は 4 から 7。
template <int Digits> [[gnu::always_inline]] inline void write_thousand(char* dst, unsigned prefix, char sep) {
 constexpr unsigned width= Digits + 1;
 std::array<char, 8 * width> leading{};
 for(unsigned i= 0; i < 8; ++i) {
  std::memcpy(leading.data() + i * width, DIGITS4[prefix].data() + (7 - Digits), Digits - 3);
  leading[i * width + Digits]= sep;
 }
 const auto mask= std::bit_cast<std::array<std::uint64_t, width>>(leading);
 for(unsigned i= 0; i < 125; ++i)
  for(unsigned j= 0; j < width; ++j) {
   const std::uint64_t w= SUFFIX_TILE<Digits>[i * width + j] | mask[j];
   std::memcpy(dst + (i * width + j) * 8, &w, 8);
  }
}
}  // namespace printer_fixed_internal
class PrinterFixed: public Printer {
 public:
  // x (Digits 桁) を Digits 桁で書き、sep を続ける。
  template <int Digits> [[gnu::always_inline]] PrinterFixed& put_fixed(unsigned long long x, char sep= ' ') {
   char* const p= room(Digits + 4);
   printer_fixed_internal::put_digits<Digits>(p, x);
   p[Digits]= sep;
   len_+= Digits + 1;
   return *this;
  }
  // first から count 個の連続した整数 (どれも Digits 桁) を、Digits 桁ずつ sep で区切って書く。
  template <int Digits> PrinterFixed& put_consecutive(unsigned long long first, std::size_t count, char sep= ' ') {
   static_assert(1 <= Digits && Digits <= 20);
   while(count) {
    if constexpr(4 <= Digits && Digits <= 7) {
     if(first % 1000 == 0 && count >= 1000) {
      printer_fixed_internal::write_thousand<Digits>(room(1000 * (Digits + 1)), unsigned(first / 1000), sep);
      len_+= 1000 * (Digits + 1), first+= 1000, count-= 1000;
      continue;
     }
    }
    constexpr std::size_t CHUNK= (CAP - 8) / (Digits + 1);
    const std::size_t n= std::min(count, CHUNK);
    char* const p= room(n * (Digits + 1) + 4);
    for(std::size_t i= 0; i < n; ++i) {
     printer_fixed_internal::put_digits<Digits>(p + i * (Digits + 1), first + i);
     p[i * (Digits + 1) + Digits]= sep;
    }
    len_+= n * (Digits + 1), first+= n, count-= n;
   }
   return *this;
  }
};
