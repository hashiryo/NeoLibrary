#pragma once
// 整数の長い列をまとめて書く Printer。使い方と書く文字は Printer と同じで、AVX2 を使う (arm は SIMDe)。
// 32 bit と 64 bit の整数と、法を持つ整数の型 (ZMod など) の並びを out << v、out.print(v)、out.print_lines(v) で書くとき、2 個か 8 個ずつ同時に文字に直す。
// ほかの型の並びと、out << x で 1 個ずつ書くときは、Printer と変わらない。
#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <utility>
#include "neo/base/core/io/Printer.hpp"
#include "neo/base/core/util/simd.hpp"
namespace printer_simd_internal {
using u32= std::uint32_t;
using u64= std::uint64_t;
// 書く整数。法を持つ整数の型なら val()。
template <class T> auto value(const T& x) {
 if constexpr (printer_internal::is_modular_v<T>) return x.val();
 else return x;
}
template <class T> using value_t= decltype(value(std::declval<const T&>()));
// まとめて書く型。
template <class T> constexpr bool is_bulk_v= false;
template <class T> requires(std::is_integral_v<T> || printer_internal::is_modular_v<T>) constexpr bool is_bulk_v<T> = sizeof(value_t<T>) == 4 || sizeof(value_t<T>) == 8;
inline constexpr std::size_t CHUNK= 256;            // 1 回に書く数。8 の倍数
inline constexpr std::size_t ROOM= CHUNK * 21 + 32;  // 1 回に書く文字の数と、はみ出して触れる分。1 個は符号と区切りを入れて 21 文字まで
// 16 bit ずつの 100 未満の値を、2 文字にする。
inline __m256i chars2(__m256i x) {
 const __m256i t= _mm256_mulhi_epu16(x, _mm256_set1_epi16(6554));  // x / 10
 return _mm256_add_epi16(_mm256_sub_epi16(_mm256_slli_epi16(x, 8), _mm256_mullo_epi16(t, _mm256_set1_epi16(2559))), _mm256_set1_epi16(0x3030));
}
// 32 bit の値 8 個の下の 8 桁を、8 文字ずつにする。a に 0、1、4、5 番、b に 2、3、6、7 番が入る。10^8 で割った商を返す。
inline __m256i chars8(__m256i x, __m256i& a, __m256i& b) {
 const __m256i m= _mm256_set1_epi64x(3518437209), e4= _mm256_set1_epi16(10000);
 const __m256i h= _mm256_srli_epi32(_mm256_blend_epi32(_mm256_srli_epi64(_mm256_mul_epu32(x, m), 32), _mm256_mul_epu32(_mm256_srli_epi64(x, 32), m), 0xAA), 13);  // x / 10^4
 const __m256i q= _mm256_srli_epi16(_mm256_mulhi_epu16(_mm256_srli_epi32(h, 4), _mm256_set1_epi16(short(53688))), 9);  // h / 10^4
 // 10^4 で割った余りは下の 16 bit だけで求まる。上の 4 桁と下の 4 桁を、16 bit ずつに並べる。
 const __m256i u= _mm256_sub_epi16(h, _mm256_mullo_epi16(q, e4)), l= _mm256_sub_epi16(x, _mm256_mullo_epi16(h, e4));
 const __m256i w= _mm256_blend_epi16(u, _mm256_slli_epi32(l, 16), 0xAA);
 const __m256i s= _mm256_srli_epi16(_mm256_mulhi_epu16(w, _mm256_set1_epi16(5243)), 3);  // w / 100
 const __m256i c= chars2(s), d= chars2(_mm256_sub_epi16(w, _mm256_mullo_epi16(s, _mm256_set1_epi16(100))));
 a= _mm256_unpacklo_epi16(c, d), b= _mm256_unpackhi_epi16(c, d);
 return q;
}
// '0' でない数字の位置に 1 を立てる。区切りの文字は '0' より小さいので 0 になる。
inline u32 nonzero(__m256i x) { return u32(_mm256_movemask_epi8(_mm256_cmpgt_epi8(x, _mm256_set1_epi8('0')))); }
// write32 と write64 は、x[0] から x[n - 1] を p から書き、どれのあとにも sep を書いて、終わりの次の位置を返す (n は CHUNK 以下)。
// Minus なら、minus[i] が 1 の所に '-' を付ける。
// 1 個ごとに同じ幅の欄に、sep、0 で埋めた数字の順に並べておき、先頭の 0 を飛ばして写す。次の欄の先頭が sep なので、数字に続けて sep も写る。
template <bool Minus> char* write32(char* p, u32* x, const unsigned char* minus, std::size_t n, char sep) {
 alignas(32) char r[CHUNK * 16 + 32];
 std::uint16_t digit[CHUNK];  // 欄の中で、'0' でない数字の位置。最後の桁はいつも 1
 const __m256i s= _mm256_set1_epi8(sep), order= _mm256_setr_epi32(0, 2, 4, 6, 1, 3, 5, 7);
 _mm256_storeu_si256((__m256i*)(x + n), _mm256_setzero_si256());
 std::size_t i= 0;
 for (; i < n; i+= 8) {
  __m256i a, b;
  const __m256i q= chars8(_mm256_permutevar8x32_epi32(_mm256_loadu_si256((const __m256i*)(x + i)), order), a, b), t= chars2(_mm256_slli_epi32(q, 16));
  const __m256i f= _mm256_unpacklo_epi32(s, t), g= _mm256_unpackhi_epi32(s, t);
  const __m256i v[4]= {_mm256_unpacklo_epi64(f, a), _mm256_unpackhi_epi64(f, a), _mm256_unpacklo_epi64(g, b), _mm256_unpackhi_epi64(g, b)};
#pragma GCC unroll 4
  for (int k= 0; k < 4; ++k) {
   const u32 z= nonzero(v[k]) | 0x80008000;
   _mm256_store_si256((__m256i*)(r + 16 * i + 32 * k), v[k]), std::memcpy(digit + i + 2 * k, &z, 4);
  }
 }
 r[16 * i]= sep;
 for (std::size_t k= 0; k < n; ++k) {
  const int z= std::countr_zero(u32(digit[k]));
  if constexpr (Minus) *p= '-', p+= minus[k];
  _mm_storeu_si128((__m128i*)p, _mm_loadu_si128((const __m128i*)(r + 16 * k + z))), p+= 17 - z;
 }
 return p;
}
template <bool Minus> char* write64(char* p, const u64* x, const unsigned char* minus, std::size_t n, char sep) {
 constexpr u64 E8= 100000000;
 alignas(32) char r[CHUNK * 32 + 32];
 alignas(32) u32 y[CHUNK * 4 + 4];  // 8 桁ずつに分けた値
 for (std::size_t i= 0; i < n; ++i) {
  const u64 q= x[i] / E8, h= q / E8;
  y[4 * i]= 0, y[4 * i + 1]= u32(h), y[4 * i + 2]= u32(q - h * E8), y[4 * i + 3]= u32(x[i] - q * E8);
 }
 std::fill_n(y + 4 * n, 4, 0);
 const __m256i s= _mm256_set1_epi8(sep);
 std::size_t i= 0;
 for (; i < n; i+= 2) {
  __m256i a, b;
  chars8(_mm256_load_si256((const __m256i*)(y + 4 * i)), a, b);
  _mm256_store_si256((__m256i*)(r + 32 * i), _mm256_blend_epi32(_mm256_permute2x128_si256(a, b, 0x20), s, 3));
  _mm256_store_si256((__m256i*)(r + 32 * i + 32), _mm256_blend_epi32(_mm256_permute2x128_si256(a, b, 0x31), s, 3));
 }
 r[32 * i]= sep;
 for (std::size_t k= 0; k < n; ++k) {
  const int z= std::countr_zero(nonzero(_mm256_load_si256((const __m256i*)(r + 32 * k))) | u32(1) << 31);
  if constexpr (Minus) *p= '-', p+= minus[k];
  _mm256_storeu_si256((__m256i*)p, _mm256_loadu_si256((const __m256i*)(r + 32 * k + z))), p+= 33 - z;
 }
 return p;
}
// a[0] から a[n - 1] を p から書き、どれのあとにも sep を書いて、終わりの次の位置を返す。n は CHUNK 以下で、p の先は ROOM byte あけること。
template <class T> char* write(char* p, const T* a, std::size_t n, char sep) {
 using V= value_t<T>;
 using U= std::make_unsigned_t<V>;
 std::conditional_t<sizeof(V) == 4, u32, u64> x[CHUNK + 8];
 unsigned char minus[CHUNK];
 U any= 0;
 V sign= 0;
 for (std::size_t i= 0; i < n; ++i) {
  const V v= value(a[i]);
  if constexpr (std::is_signed_v<V>) x[i]= v < 0 ? U(0) - U(v) : U(v), sign|= v;
  else x[i]= v;
  any|= x[i];
 }
 bool neg= false;
 if constexpr (std::is_signed_v<V>)
  if (neg= sign < 0; neg)
   for (std::size_t i= 0; i < n; ++i) minus[i]= value(a[i]) < 0;
 if constexpr (sizeof(V) == 4) return neg ? write32<true>(p, x, minus, n, sep) : write32<false>(p, x, minus, n, sep);
 else if (any >> 32) return neg ? write64<true>(p, x, minus, n, sep) : write64<false>(p, x, minus, n, sep);
 else {
  u32 y[CHUNK + 8];
  for (std::size_t i= 0; i < n; ++i) y[i]= u32(x[i]);
  return neg ? write32<true>(p, y, minus, n, sep) : write32<false>(p, y, minus, n, sep);
 }
}
}
class PrinterSimd: public Printer {
 public:
  template <class T> PrinterSimd& operator<<(const T& x) {
   put(x);
   return *this;
  }
  // Printer と同じく、文字列は呼ぶ側に展開させる。
  [[gnu::always_inline]] PrinterSimd& operator<<(const char* s) {
   append(s, std::strlen(s));
   return *this;
  }
  template <class T, class... Rest> void print(const T& a, const Rest&... rest) {
   put(a);
   ((put(' '), put(rest)), ...);
   put('\n');
  }
  template <class T> void print_lines(const T& v) { put_each(v.data(), v.size(), '\n'); }
 private:
  template <class T> void put(const T& x) {
   if constexpr (printer_internal::is_sequence_v<T>) put_each(x.data(), x.size(), ' '), len_-= x.size() > 0;
   else Printer::put(x);
  }
  template <class T> void put_each(const T* a, std::size_t n, char sep) {
   if constexpr (printer_simd_internal::is_bulk_v<T>) {
    for (std::size_t m; n; a+= m, n-= m) {
     char* const p= room(printer_simd_internal::ROOM);
     len_+= std::size_t(printer_simd_internal::write(p, a, m= std::min(n, printer_simd_internal::CHUNK), sep) - p);
    }
   } else
    for (std::size_t i= 0; i < n; ++i) put(a[i]), put(sep);
  }
};
