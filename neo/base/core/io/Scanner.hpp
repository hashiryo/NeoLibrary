#pragma once
// 入力を速く読む道具。fd 0 から read(2) で来ている分だけを読み足す。
// 入力を最初に全部読む形ではないので、対話の問題でも、届いた分だけで読める。
// 長いトークンは領域を倍々に広げて受け、その領域を指す std::string_view として型の read に渡す (写さない)。
// 読める型は、符号つきと符号なしの整数 (64 bit までと __int128)、char (空白でない次の 1 文字)、std::string (トークン)、
// 浮動小数点数、static T read(std::string_view) を持つ型 (BigInt、ZMod、GF2p64 など)、
// in から >> で読む static T read(In&) を持つ型 (幾何の型)、法を持つ整数の型 (static mod() と val() を持つ型。ZMod など)、
// これらを並べた std::pair、std::tuple、std::array (前から順に読む) と、大きさを決めた std::vector と std::span。
// 型の側の read を先に見て、無いときだけ整数の決まりに落ちる。
// 法を持つ整数の型は、18 桁までのトークンなら整数で読んでから剰余にし、それより長ければ read があれば read で、無ければ桁ごとに法で畳んで読む (値は同じ)。
// 入力の終わりを過ぎて読もうとしたときと、整数か浮動小数点数のトークンが読めないときは、stderr に 1 行出して exit(1) する。
// 入力の終わりまで読む問題は while (!in.eof()) で回す。in >> n && n のような std::cin と同じ書き方もできる (真偽は常に真)。
// scanf や std::cin と混ぜてはいけない (Scanner は fd 0 から直接読むので、stdio のバッファと食い違う)。同じ fd に 2 つ以上の Scanner を作ってもいけない。
// read(2) の所だけ #ifdef で切り替える (Windows は _read)。Windows では確かめていない。
#include <array>
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <span>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif
namespace scanner_internal {
#ifdef __SIZEOF_INT128__
using wide_unsigned= unsigned __int128;
#else
using wide_unsigned= unsigned long long;
#endif
// 空白は空白、\t、\n、\r。
constexpr bool is_white(char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r'; }
// p から 8 文字がどれも数字なら、その 8 桁の値を w に置いて true を返す。little endian の機械だけで使い、ほかは 1 桁ずつ読む。
inline bool digits8(const char* p, unsigned long long& w) {
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
 unsigned long long x;
 std::memcpy(&x, p, 8);
 x-= 0x3030303030303030ull;  // 数字なら、どのバイトも 0 から 9 になる
 if ((x | (x + 0x7676767676767676ull)) & 0x8080808080808080ull) return false;
 x= x * 10 + (x >> 8);  // 2 桁ずつ (下位の 8 bit に入る)
 x= ((x & 0x000000FF000000FFull) * (100 + (1000000ull << 32)) + ((x >> 16) & 0x000000FF000000FFull) * (1 + (10000ull << 32))) >> 32;
 w= x;
 return true;
#else
 (void)p, (void)w;
 return false;
#endif
}
[[noreturn]] inline void fail(const char* message) {
 std::fprintf(stderr, "Scanner: %s\n", message);
 std::exit(1);
}
// 読めなかったトークンの先頭を添えて落とす。長いトークンでも stderr を埋めないよう、先頭の 32 文字までにする。
[[noreturn]] inline void fail_token(const char* message, std::string_view token) {
 const std::size_t n= token.size() < 32 ? token.size() : 32;
 std::fprintf(stderr, "Scanner: %s (トークンの先頭: %.*s%s)\n", message, int(n), token.data(), n < token.size() ? "..." : "");
 std::exit(1);
}
template <class T> struct is_vector: std::false_type {};
template <class T> struct is_vector<std::vector<T>>: std::true_type {};
template <class T> constexpr bool is_vector_v= is_vector<T>::value;
// std::pair、std::tuple、std::array。
template <class T> constexpr bool is_tuple_v= requires { std::tuple_size<T>::value; };
template <class T> constexpr bool is_array_v= false;
template <class T, std::size_t N> constexpr bool is_array_v<std::array<T, N>> = true;
// 要素を順に読む並び。
template <class T> constexpr bool is_sequence_v= is_vector_v<T> || is_array_v<T>;
template <class T> constexpr bool is_sequence_v<std::span<T>> = true;
// static T read(std::string_view) を持つ型。
template <class T> constexpr bool has_read_v= requires(std::string_view s) { T::read(s); };
// in から >> で読む static T read(In&) を持つ型 (幾何の型)。In は Scanner か istream。
template <class T, class In> constexpr bool has_in_read_v= requires(In& in) { T::read(in); };
// 法を持つ整数の型 (ZMod など)。static mod() と val() を持ち、T(long long) で剰余になる。
template <class T> constexpr bool is_modular_v= requires(const T& x) { T::mod(); x.val(); T(0ll); };
template <class T> constexpr bool always_false_v= false;
#ifdef __SIZEOF_INT128__
template <class T> constexpr bool is_int128_v= std::is_same_v<T, __int128> || std::is_same_v<T, unsigned __int128>;
#else
template <class T> constexpr bool is_int128_v= false;
#endif
}
// 入力を読む道具。1 つの翻訳単位に 1 つ作り、in >> x と in.read(...) で読む。
class Scanner {
 public:
  // fd は既定で 0 (標準入力)。buffer_size は最初の領域の大きさで、トークンが収まらなければ倍々に広げる。
  explicit Scanner(int fd= 0, std::size_t buffer_size= std::size_t(1) << 16)
      : fd_(fd), buf_(new char[buffer_size ? buffer_size : 1]), cap_(buffer_size ? buffer_size : 1) {}
  Scanner(const Scanner&)= delete;
  Scanner& operator=(const Scanner&)= delete;
  // in.read() の戻り値。int n = in.read(); のように、そのまま T として受ける。
  // 変換は && 付きなので、auto x = in.read(); と受けた x を使うと組めない (読み漏れを防ぐ)。
  struct Reader {
   Scanner& in;
   template <class T> operator T() && { return in.read_one<T>(); }
  };
  Reader read() { return Reader{*this}; }
  // 左から順に読んで tuple で返す。auto [a, b] = in.read<int, long long>(); は a、b の順に読む。
  template <class T, class... Rest> std::tuple<T, Rest...> read() { return std::tuple<T, Rest...>{read_one<T>(), read_one<Rest>()...}; }
  template <class T> std::vector<T> read_vec(int n) {
   std::vector<T> v(n);
   for (auto& e : v) read_into(e);
   return v;
  }
  // 左から順に読む。std::vector を渡すと、大きさを決めた分だけ要素を順に読む。
  template <class T> Scanner& operator>>(T& x) {
   read_into(x);
   return *this;
  }
  // 並びの一部だけを読む。a[1] から読むなら in >> std::span(a).subspan(1)。
  template <class T> Scanner& operator>>(std::span<T> x) {
   read_into(x);
   return *this;
  }
  // std::cin と同じ書き方 (for (int n; in >> n && n;) など) のための真偽。Scanner は読めないときに exit するので、
  // 真偽を見る時点では常に真になる。入力の終わりで止める読み方には eof() を使う。
  explicit operator bool() const noexcept { return true; }
  // 空白を読み飛ばし、入力が残っていなければ true を返す。ファイルの終わりまで読む問題で while (!in.eof()) と使う。
  bool eof() { return !skip_white(); }
 protected:  // ScannerSimd が、読んだ分の領域と 1 個ずつの読み方を使う
  template <class T> void read_into(T& x) {
   if constexpr (scanner_internal::is_sequence_v<T>) {
    for (auto& e : x) read_into(e);
   } else if constexpr (scanner_internal::is_tuple_v<T>) std::apply([this](auto&... e) { (this->read_into(e), ...); }, x);
   else x= read_one<T>();
  }
  template <class T> T read_one() {
   if constexpr (scanner_internal::is_tuple_v<T>) {
    T x;
    read_into(x);
    return x;
   } else if constexpr (scanner_internal::is_modular_v<T>) return read_modular<T>();
   else if constexpr (scanner_internal::has_read_v<T>) return T::read(next_token());
   else if constexpr (scanner_internal::has_in_read_v<T, Scanner>) return T::read(*this);
   else if constexpr (std::is_same_v<T, char>) return read_char();
   else if constexpr (std::is_same_v<T, std::string>) return std::string(next_token());
   else if constexpr (std::is_same_v<T, bool>) return read_integer<unsigned>() != 0;
   else if constexpr (scanner_internal::is_int128_v<T> || std::is_integral_v<T>) return read_integer<T>();
   else if constexpr (std::is_floating_point_v<T>) return read_floating<T>();
   else static_assert(scanner_internal::always_false_v<T>, "Scanner が読めない型");
  }
  int fd_;
  std::unique_ptr<char[]> buf_;
  std::size_t cap_= 0, pos_= 0, len_= 0;
  bool eof_= false;
  // 領域の後ろに、来ている分だけを読み足す。読めたら true、入力の終わりか読みのエラーなら false。
  bool fill() {
   if (eof_) return false;
   if (len_ == cap_) grow();
   std::ptrdiff_t got;
   do {
#ifdef _WIN32
    got= ::_read(fd_, buf_.get() + len_, unsigned(cap_ - len_));
#else
    got= ::read(fd_, buf_.get() + len_, cap_ - len_);
#endif
   } while (got < 0 && errno == EINTR);
   if (got <= 0) {
    eof_= true;
    return false;
   }
   len_+= std::size_t(got);
   return true;
  }
  void grow() {
   const std::size_t ncap= cap_ ? cap_ * 2 : 1;
   std::unique_ptr<char[]> nb(new char[ncap]);
   if (len_) std::memcpy(nb.get(), buf_.get(), len_);
   buf_= std::move(nb);
   cap_= ncap;
  }
  // 空白を飛ばして次のトークンの先頭に pos_ を合わせる。入力の終わりなら false。
  // 読んだ分を使い切ったら、先頭から読み直す。
  bool skip_white() {
   for (;;) {
    while (pos_ < len_ && scanner_internal::is_white(buf_[pos_])) ++pos_;
    if (pos_ < len_) return true;
    pos_= len_= 0;
    if (!fill()) return false;
   }
  }
  // 次のトークン。領域を指す view を返すので、次の読みの前に使い切ること。
  // トークンが読んだ分の終わりにかかったら、読み終えた前の部分を捨ててトークンを先頭に詰めてから読み足す。
  // 詰めないと、領域がいっぱいのときに前の部分ごと倍に広げるので、領域が入力の長さまで育つ。
  // 詰めたあとも領域がいっぱいなら、トークンが領域より長いので、fill が倍に広げる。
  // 返す view はトークンを読み終えてから作るので、指し先は動かない。
  std::string_view next_token() {
   if (!skip_white()) scanner_internal::fail("入力の終わりを過ぎて読もうとした。問題の入力の形を確かめる");
   std::size_t start= pos_;
   for (;;) {
    while (pos_ < len_ && !scanner_internal::is_white(buf_[pos_])) ++pos_;
    if (pos_ < len_) break;
    if (start > 0) {
     std::memmove(buf_.get(), buf_.get() + start, len_ - start);
     pos_-= start, len_-= start, start= 0;
    }
    if (!fill()) break;
   }
   return std::string_view(buf_.get() + start, pos_ - start);
  }
  char read_char() {
   if (!skip_white()) scanner_internal::fail("入力の終わりを過ぎて読もうとした。問題の入力の形を確かめる");
   return buf_[pos_++];
  }
  // 次のトークンが読んだ分の中で終わっていれば、符号と 10 進の桁を、切り出さずに直に読む (8 桁ずつまとめて足す)。
  // トークンが読んだ分の終わりにかかるときと、桁が most を超えるときは、何も進めずに false を返すので、切り出してから読む。
  template <class W> [[gnu::always_inline]] bool read_digits(W& v, bool& minus, std::ptrdiff_t most) {
   if (!skip_white()) scanner_internal::fail("入力の終わりを過ぎて読もうとした。問題の入力の形を確かめる");
   const char *p= buf_.get() + pos_, *const e= buf_.get() + len_;
   minus= *p == '-';
   p+= minus || *p == '+';
   const char* const first= p;
   v= 0;
   for (unsigned long long w; p + 8 <= e && scanner_internal::digits8(p, w); p+= 8) v= v * 100000000 + W(w);
   while (p < e && unsigned(*p - '0') < 10) v= v * 10 + W(*p++ - '0');
   if (p == first || p - first > most) return false;
   while (p < e && !scanner_internal::is_white(*p)) ++p;  // 数字のあとに続く文字は、トークンの残りとして読み捨てる
   if (p == e) return false;
   pos_= std::size_t(p - buf_.get());
   return true;
  }
  // 符号と 10 進の桁を読む。型の幅を超えた分は 2^64 (128 bit の型なら 2^128) で切り捨てる。
  template <class T> T read_integer() {
   using U= std::make_unsigned_t<T>;
   std::conditional_t<(sizeof(T) <= 8), unsigned long long, scanner_internal::wide_unsigned> w;
   bool minus;
   if (read_digits(w, minus, PTRDIFF_MAX)) return T(minus ? U(0) - U(w) : U(w));
   const std::string_view s= next_token();
   std::size_t first= 0;
   bool neg= false;
   if (first < s.size() && (s[first] == '-' || s[first] == '+')) {
    neg= s[first] == '-';
    ++first;
   }
   if (first == s.size() || s[first] < '0' || s[first] > '9') scanner_internal::fail_token("整数のトークンが読めなかった。問題の入力の形を確かめる", s);
   scanner_internal::wide_unsigned v= 0;
   for (std::size_t i= first; i < s.size() && s[i] >= '0' && s[i] <= '9'; ++i) v= v * 10 + scanner_internal::wide_unsigned(s[i] - '0');
   return T(neg ? U(0) - U(v) : U(v));
  }
  template <class T> T read_floating() {
   const std::string_view s= next_token();
   char small[64];
   std::string big;
   const char* p;
   if (s.size() < sizeof small) {
    std::memcpy(small, s.data(), s.size());
    small[s.size()]= '\0';
    p= small;
   } else {
    big.assign(s.data(), s.size());
    p= big.c_str();
   }
   char* end;
   T v;
   if constexpr (std::is_same_v<T, float>) v= std::strtof(p, &end);
   else if constexpr (std::is_same_v<T, double>) v= std::strtod(p, &end);
   else v= std::strtold(p, &end);
   if (end == p) scanner_internal::fail_token("浮動小数点数のトークンが読めなかった。問題の入力の形を確かめる", s);
   return v;
  }
  // 法を持つ整数の型。18 桁までは整数で読んでから剰余にし、長いトークンは桁ごとに法で畳む (10 万桁の数もそのまま読める)。
  template <class T> T read_modular() {
   unsigned long long v;
   bool minus;
   if (read_digits(v, minus, 18)) return T(minus ? -(long long)v : (long long)v);
   const std::string_view s= next_token();
   if constexpr (scanner_internal::has_read_v<T>) return T::read(s);
   std::size_t first= 0;
   bool neg= false;
   if (first < s.size() && (s[first] == '-' || s[first] == '+')) {
    neg= s[first] == '-';
    ++first;
   }
   if (first == s.size() || s[first] < '0' || s[first] > '9') scanner_internal::fail_token("整数のトークンが読めなかった。問題の入力の形を確かめる", s);
   const unsigned long long m= (unsigned long long)T::mod();
   unsigned long long r= 0;
   for (std::size_t i= first; i < s.size() && s[i] >= '0' && s[i] <= '9'; ++i)
    r= (unsigned long long)((scanner_internal::wide_unsigned(r) * 10 + (unsigned long long)(s[i] - '0')) % m);
   return neg && r ? T(-(long long)r) : T((long long)r);
  }
};
