#pragma once
// 整数の長い列をまとめて読む Scanner。使い方は Scanner と同じで、AVX2 を使う (arm は SIMDe)。
// 32 bit と 64 bit の整数と、法を持つ整数の型 (ZMod など) の vector を in >> a か in.read_vec<T>(n) で読むとき、64 文字ずつ空白の位置を調べ、4 個か 8 個ずつ同時に数に直す。
// 32 bit と 64 bit の整数だけの組 (std::pair、std::tuple、std::array と、幾何の Point など) の vector も、整数の列としてまとめて読んでから組に分ける。
// ほかの型の vector と、in >> x で 1 個ずつ読むときは、Scanner と変わらない。
// 読み足すのは Scanner の読み方で、まとめて読むのは届いた分の中だけ。Scanner より余分に入力を待つことはないので、対話の問題でも使える。
// 数字、空白、先頭の '-' のほかの文字がある所と、24 文字 (法を持つ整数の型なら 18 文字) を超えるトークンは 1 個ずつ読む。読む値はいつも Scanner と同じ。
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <span>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/io/Scanner.hpp"
#include "neo/base/core/util/simd.hpp"
namespace scanner_simd_internal {
// まとめて読む型。
template <class T> constexpr bool is_word_v= std::is_integral_v<T> && (sizeof(T) == 4 || sizeof(T) == 8);
template <class T> constexpr bool is_bulk_v= scanner_internal::is_modular_v<T> || is_word_v<T>;
// 読んだ整数の列 p から、組の成分に順に渡す In。K が 32 bit なら K の成分だけ、64 bit なら 32 bit と 64 bit の整数の成分を受ける。p が空なら、個数だけを数える。
template <class K> struct Values {
 const K* p;
 std::size_t n= 0;
 template <class T> requires(is_word_v<T> && (sizeof(K) == 8 || std::is_same_v<T, K>)) Values& operator>>(T& x) { return x= p ? T(p[n]) : T(), ++n, *this; }
 template <class T> requires(scanner_internal::has_in_read_v<T, Values>) Values& operator>>(T& x) { return x= T::read(*this), *this; }
};
template <class T, class K> constexpr bool is_part_v= requires(Values<K>& in, T& x) { in >> x; };
template <class A, class B, class K> constexpr bool is_part_v<std::pair<A, B>, K> = is_part_v<A, K> && is_part_v<B, K>;
template <class... A, class K> constexpr bool is_part_v<std::tuple<A...>, K> = (is_part_v<A, K> && ...);
template <class A, std::size_t N, class K> constexpr bool is_part_v<std::array<A, N>, K> = is_part_v<A, K>;
template <class K, class T> void take(Values<K>& in, T& x) {
 if constexpr (scanner_internal::is_array_v<T>)
  for (auto& e : x) take(in, e);
 else if constexpr (scanner_internal::is_tuple_v<T>) std::apply([&in](auto&... e) { (take(in, e), ...); }, x);
 else in >> x;
}
// 組の成分を読む整数の型。整数だけの組でなければ void。
template <class T> using part_t= std::conditional_t<is_part_v<T, int>, int, std::conditional_t<is_part_v<T, unsigned>, unsigned, std::conditional_t<is_part_v<T, long long>, long long, void>>>;
// 前の 32 byte が 0 で、後ろの 32 byte が 0xFF。l byte ずらして読むと、後ろの l byte だけを残すマスクになる。
alignas(64) inline constexpr std::array<unsigned char, 64> KEEP= [] {
 std::array<unsigned char, 64> a{};
 for (int i= 32; i < 64; ++i) a[i]= 0xFF;
 return a;
}();
inline __m256i load(const void* p) { return _mm256_loadu_si256((const __m256i*)p); }
// 64 byte の比べた結果を、下の bit から順に並べる。
inline std::uint64_t bits(__m256i x, __m256i y) { return std::uint64_t(std::uint32_t(_mm256_movemask_epi8(y))) << 32 | std::uint32_t(_mm256_movemask_epi8(x)); }
// 空白 (' '、\t、\n、\r)。下の 4 bit で表を引き、元の文字と同じなら空白。
inline __m256i is_white(__m256i x) {
 const __m256i t= _mm256_setr_epi8(' ', 0, 0, 0, 0, 0, 0, 0, 0, '\t', '\n', 0, 0, '\r', 0, 0, ' ', 0, 0, 0, 0, 0, 0, 0, 0, '\t', '\n', 0, 0, '\r', 0, 0);
 return _mm256_cmpeq_epi8(_mm256_shuffle_epi8(t, x), x);
}
// 数字。'0' から '9' を 118 から 127 に写し、符号つきの大小で比べる。
inline __m256i is_digit(__m256i x) { return _mm256_cmpgt_epi8(_mm256_add_epi8(x, _mm256_set1_epi8(127 - '9')), _mm256_set1_epi8(117)); }
// p から len 文字の中のトークンを、64 文字ずつ探す。見つけた数を返す。want 個以上見つけるか、残りが 64 文字に足りないか、まとめて読めない文字に当たると止まる。
// s[k + 1] - 1 に、トークン k のすぐ次の空白の位置を置く。s[0] = 0 なので、トークン k は s[k] から s[k + 1] - 1 の手前までにある (空白が続くときは、前に空白が付く)。
// Signed なら、'-' で始まるトークンがあったかを minus に置き、あったときだけ、トークン k が '-' で始まるかどうかを neg[k] に 1 か 0 で置く。
template <bool Signed> std::size_t split(const char* p, std::size_t len, std::size_t want, std::uint32_t* s, std::uint32_t* neg, bool& minus) {
 std::size_t cnt= 0;
 std::uint64_t after_white= 1, after_minus= 0, carry= 0;
 minus= false;
 for (std::size_t q= 0; cnt < want && q + 64 <= len; q+= 64) {
  const __m256i x= load(p + q), y= load(p + q + 32), wx= is_white(x), wy= is_white(y);
  __m256i okx= _mm256_or_si256(wx, is_digit(x)), oky= _mm256_or_si256(wy, is_digit(y));
  const std::uint64_t w= bits(wx, wy), first= w << 1 | after_white;  // first は、空白のすぐ次の位置
  std::uint64_t sign= 0;
  if constexpr (Signed) {
   const __m256i mx= _mm256_cmpeq_epi8(x, _mm256_set1_epi8('-')), my= _mm256_cmpeq_epi8(y, _mm256_set1_epi8('-'));
   okx= _mm256_or_si256(okx, mx), oky= _mm256_or_si256(oky, my);
   if (const std::uint64_t m= bits(mx, my); m | carry | after_minus) {
    if ((m & ~first) | (w & (m << 1 | after_minus))) break;  // 先頭にない '-' と、数字の続かない '-'
    if (!minus) minus= true, std::fill_n(neg, cnt, 0);
    // t はトークンの文字の所が 1。先頭の '-' の bit を足すと、そのトークンの 1 の並びが繰り上がり、すぐ次の空白の所に 1 が立つ。
    const std::uint64_t t= ~w, u= t + m;
    sign= u + carry, carry= (u < t) | (sign < u), after_minus= m >> 63;
   }
  }
  if (_mm256_movemask_epi8(_mm256_and_si256(okx, oky)) != -1) break;
  std::uint64_t e= w & ~first;  // トークンのすぐ次の空白
  after_white= w >> 63;
  const std::size_t end= cnt + std::size_t(std::popcount(e));
  const auto put= [&](auto with_sign) {
   for (; cnt < end; cnt+= 8) {
#pragma GCC unroll 8
    for (int i= 0; i < 8; ++i, e&= e - 1) {
     const int z= std::countr_zero(e);
     s[cnt + i + 1]= std::uint32_t(q) + std::uint32_t(z) + 1;
     if constexpr (with_sign()) neg[cnt + i]= std::uint32_t(sign >> (z & 63)) & 1;
    }
   }
  };
  if (Signed && minus) put(std::true_type{});
  else put(std::false_type{});
  cnt= end;
 }
 return cnt;
}
// 文字を数字にして (空白と '-' は 0 になる)、4 桁ずつの値にする。
inline __m256i digits4(__m256i x) {
 x= _mm256_subs_epu8(x, _mm256_set1_epi8('0'));
 return _mm256_madd_epi16(_mm256_maddubs_epi16(x, _mm256_set1_epi16(0x010A)), _mm256_set1_epi32(0x00010064));
}
// トークン i と j の後ろの 16 文字を、128 bit ずつに並べる。
inline __m256i tail16(const char* p, const std::uint32_t* s, int i, int j) {
 const auto one= [&](int k) { return _mm_and_si128(_mm_loadu_si128((const __m128i*)(p + s[k + 1] - 17)), _mm_loadu_si128((const __m128i*)(KEEP.data() + 15 + (s[k + 1] - s[k])))); };
 return _mm256_inserti128_si256(_mm256_castsi128_si256(one(i)), one(j), 1);
}
// 4 桁ずつの値の列 2 本から、8 桁ずつの値を作る。
inline __m256i digits8(__m256i a, __m256i b) { return _mm256_madd_epi16(_mm256_packus_epi32(a, b), _mm256_set1_epi32(0x00012710)); }
// 64 bit ごとの (上の 8 桁, 下の 8 桁) を、1 つの値にする。
inline __m256i join8(__m256i y) { return _mm256_add_epi64(_mm256_mul_epu32(y, _mm256_set1_epi64x(100000000)), _mm256_srli_epi64(y, 32)); }
// 64 bit の値 8 個の下の 32 bit を、順に並べる。
inline __m256i low32(__m256i a, __m256i b) { return _mm256_permute4x64_epi64(_mm256_castps_si256(_mm256_shuffle_ps(_mm256_castsi256_ps(a), _mm256_castsi256_ps(b), 0x88)), 0xD8); }
// 16 文字までのトークン 8 個を、32 bit の値にする。
inline __m256i eight32(const char* p, const std::uint32_t* s) {
 const __m256i a= join8(digits8(digits4(tail16(p, s, 0, 4)), digits4(tail16(p, s, 1, 5)))), b= join8(digits8(digits4(tail16(p, s, 2, 6)), digits4(tail16(p, s, 3, 7))));
 return _mm256_castps_si256(_mm256_shuffle_ps(_mm256_castsi256_ps(a), _mm256_castsi256_ps(b), 0x88));
}
// 16 文字までのトークン 4 個を、64 bit の値にする。
inline __m256i four64(const char* p, const std::uint32_t* s) { return join8(digits8(digits4(tail16(p, s, 0, 2)), digits4(tail16(p, s, 1, 3)))); }
// LONGEST 文字までのトークン 4 個を、64 bit の値にする (2^64 で切り捨てる)。
inline constexpr int LONGEST= 24;
inline __m256i four64_wide(const char* p, const std::uint32_t* s) {
 const auto one= [&](int k) { return digits4(_mm256_and_si256(load(p + s[k + 1] - 33), load(KEEP.data() + (s[k + 1] - s[k] - 1)))); };
 const __m256i a= digits8(one(0), one(1)), b= digits8(one(2), one(3));
 const __m256i h= _mm256_srli_epi64(_mm256_permute2x128_si256(a, b, 0x20), 32), l= join8(_mm256_permute2x128_si256(a, b, 0x31));  // h は、下から 17 桁目から上の 8 桁
 const __m256i u= _mm256_mul_epu32(h, _mm256_set1_epi64x(10000000000000000ll & 0xFFFFFFFF)), v= _mm256_mul_epu32(h, _mm256_set1_epi64x(10000000000000000ll >> 32));
 return _mm256_add_epi64(l, _mm256_add_epi64(u, _mm256_slli_epi64(v, 32)));
}
// p から len 文字の中の整数を、8 の倍数個、多くて n 個まとめて読んで x に置く。読んだ数を返し、読み終えた文字の数を used に置く。
// まとめて読めない所、longest 文字 (LONGEST 以下) を超えるトークン、残りの足りない所の手前で止まる。p の手前の 32 文字にも触れる (値には使わない)。
template <class T> requires std::is_integral_v<T> std::size_t parse(const char* p, std::size_t len, T* x, const std::size_t n, std::size_t& used, int longest= LONGEST) {
 constexpr bool Signed= std::is_signed_v<T>;
 constexpr std::size_t CHUNK= 1024;  // 1 回に探すトークンの数
 std::uint32_t s[CHUNK + 48], neg[Signed ? CHUNK + 48 : 1];
 bool minus;
 std::size_t done= 0;
 s[0]= 0, used= 0;
 for (std::size_t want= 64;; want= std::min(want * 2, CHUNK)) {
  const std::size_t found= std::min(split<Signed>(p, len, std::min(want, n - done), s, neg, minus), n - done) & ~std::size_t(7);
  std::size_t c= 0;
  __m256i wide= _mm256_setzero_si256();
  for (; c < found; c+= 8) {
   const __m256i l= _mm256_sub_epi32(load(s + c + 1), load(s + c));  // トークンの長さ + 1
   if (_mm256_movemask_epi8(_mm256_cmpgt_epi32(l, _mm256_set1_epi32(longest + 1)))) break;
   wide= _mm256_or_si256(wide, _mm256_cmpgt_epi32(l, _mm256_set1_epi32(17)));
  }
  const bool any_wide= _mm256_movemask_epi8(wide);
  if constexpr (sizeof(T) == 4) {
   for (std::size_t k= 0; k < c; k+= 8) {
    __m256i v= any_wide ? low32(four64_wide(p, s + k), four64_wide(p, s + k + 4)) : eight32(p, s + k);
    if (Signed && minus) {
     const __m256i m= _mm256_sub_epi32(_mm256_setzero_si256(), load(neg + k));
     v= _mm256_sub_epi32(_mm256_xor_si256(v, m), m);
    }
    _mm256_storeu_si256((__m256i*)(x + done + k), v);
   }
  } else {
   for (std::size_t k= 0; k < c; k+= 4) {
    __m256i v= any_wide ? four64_wide(p, s + k) : four64(p, s + k);
    if (Signed && minus) {
     const __m256i m= _mm256_sub_epi64(_mm256_setzero_si256(), _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i*)(neg + k))));
     v= _mm256_sub_epi64(_mm256_xor_si256(v, m), m);
    }
    _mm256_storeu_si256((__m256i*)(x + done + k), v);
   }
  }
  p+= s[c], len-= s[c], used+= s[c], done+= c;  // すぐ次の空白まで進める
  if (c < want) return done;
 }
}
// 法を持つ整数の型は、整数で読んでから剰余にする。9 文字までのトークンが続く間は 32 bit で、ほかは 18 文字まで 64 bit で読む。
template <class T> requires scanner_internal::is_modular_v<T> std::size_t parse(const char* p, std::size_t len, T* x, const std::size_t n, std::size_t& used) {
 constexpr std::size_t CHUNK= 1024;
 int a[CHUNK];
 std::size_t done= 0;
 used= 0;
 for (std::size_t c, u= 0; done < n; p+= u, len-= u, used+= u, x+= c, done+= c) {
  const std::size_t m= std::min(n - done, CHUNK);
  if (c= parse(p, len, a, m, u, 9); c) {
   if constexpr (requires { T::raw(0u); }) {  // どれも 0 以上で法より小さければ、割らずに済ませる
    __m256i t= _mm256_setzero_si256();
    for (std::size_t i= 0; i < c; i+= 8) t= _mm256_max_epu32(t, load(a + i));
    unsigned top[8];
    _mm256_storeu_si256((__m256i*)top, t);
    if (const unsigned most= *std::max_element(top, top + 8); most < 1000000000 && most < T::mod()) {
     for (std::size_t i= 0; i < c; i+= 8)
      for (std::size_t j= i; j < i + 8; ++j) x[j]= T::raw(unsigned(a[j]));
     continue;
    }
   }
   for (std::size_t i= 0; i < c; ++i) x[i]= T(a[i]);
  } else {
   long long b[CHUNK];
   if (c= parse(p, len, b, m, u, 18); !c) break;
   for (std::size_t i= 0; i < c; ++i) x[i]= T(b[i]);
  }
 }
 return done;
}
}
class ScannerSimd: public Scanner {
 public:
  using Scanner::Scanner;
  template <class T> std::vector<T> read_vec(int n) {
   std::vector<T> v(n);
   read_into(v);
   return v;
  }
  template <class T> ScannerSimd& operator>>(T& x) {
   read_into(x);
   return *this;
  }
  template <class T> ScannerSimd& operator>>(std::span<T> x) {
   read_into(x);
   return *this;
  }
 private:
  template <class T> void read_into(T& x) {
   if constexpr (scanner_internal::is_sequence_v<T>) {
    using V= typename T::value_type;
    if constexpr (scanner_simd_internal::is_bulk_v<V>) read_many(x.data(), x.size());
    else if constexpr (!std::is_void_v<scanner_simd_internal::part_t<V>>) read_tuples(x.data(), x.size());
    else for (auto& e : x) read_into(e);
   } else Scanner::read_into(x);
  }
  // 整数だけの組の列。整数の列として読んでから、組に分ける。
  template <class T> void read_tuples(T* x, std::size_t n) {
   using K= scanner_simd_internal::part_t<T>;
   constexpr std::size_t CHUNK= 1024;
   K a[CHUNK];
   scanner_simd_internal::Values<K> count{nullptr};
   T dummy;
   take(count, dummy);
   const std::size_t w= count.n, once= CHUNK / 8 / w * 8;  // 組 1 つの整数の数と、1 回に読む組の数
   if (!once) {
    for (std::size_t i= 0; i < n; ++i) read_into(x[i]);
    return;
   }
   for (std::size_t m; n; x+= m, n-= m) {
    m= std::min(n, once), read_many(a, m * w);
    scanner_simd_internal::Values<K> in{a};
    for (std::size_t i= 0; i < m; ++i) take(in, x[i]);
   }
  }
  template <class T> void read_many(T* x, const std::size_t n) {
   // まとめて読めなかったら、次に試すまでに 1 個ずつ読む数を倍にする。まとめて読めない書式が続くときに、試す手間がかさまないようにする。
   for (std::size_t i= 0, alone= 8; i < n;) {
    std::size_t c= 0, used= 0;
    while (pos_ < len_ && scanner_internal::is_white(buf_[pos_])) ++pos_;  // 先頭のトークンの長さに、前の空白を入れない
    if (n - i >= 8 && pos_ >= 32) c= scanner_simd_internal::parse(buf_.get() + pos_, len_ - pos_, x + i, n - i, used);
    alone= c ? 8 : std::min<std::size_t>(alone * 2, 1024);
    i+= c, pos_+= used;
    for (std::size_t k= 0; k < alone && i < n; ++k) x[i++]= read_one<T>();
   }
  }
};
