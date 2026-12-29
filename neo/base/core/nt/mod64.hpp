#pragma once
#include <bit>
#include <cassert>
#include <iostream>
#include <string>
#include <string_view>
#include <type_traits>
#include "neo/base/core/nt/inv_gcd.hpp"
// 1 <= M < 2^63 の任意の法 (偶数も合成数もよい) の掛け算 mul_mod と累乗 pow_mod、と実行時に法を決める薄い型。
// 法の上限 2^63 は、値どうしの和 (2M - 2) が u64 に収まり、値が i64 にも収まることから来る。
// mul_mod は 128 bit の積の剰余を取る。割り算は libgcc の呼び出しになって遅いので、速さがほぼ効かない場面 (CRT の合成、乱択)
// 向けで、速さが要る所では法ごとの部品 (ZMod、Montgomery、Barrett) を使う。
// RuntimeMod64 は ZMod<0> の 64 bit 版で、使う側の形 (演算子、pow、inv、val、mod、read、write) を ZMod にそろえてある。
// 掛け算は set_mod で作った定数で還元し (法が 2^32 以下なら Barrett、それより大きければ Div2By1Mod64)、割り算はしない。
// 逆元は法と互いに素のときだけ求まり (inv_gcd の拡張ユークリッド)、そうでなければ assert で止まる。
// 速く回す所には、法を固定して前計算を持つ還元の道具 Montgomery64 (奇数の法 < 2^62) と Div2By1Mod64 (2^64 未満の任意の法) を使う。
// 値は u64 のまま持ち、to で表現に移り、from で戻す。どちらも今の Library の MP_Mo64 と MP_D2B1 と同じ式で、
// procon-judge の self/modulo-test の記録で速かった形のまま写したもの。64 bit 級の法は値の型 (ZMod のようなもの) にはしない。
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
 unsigned long long r= mul_mod(1, 1, m);
 for (; e; e>>= 1, a= mul_mod(a, a, m))
  if (e & 1) r= mul_mod(r, a, m);
 return r;
}
// 1 <= M < 2^64 の任意の法 (偶数も合成数もよい) M の div2by1 (Granlund–Montgomery)。値は 0 以上 M 未満で持つ。
// 法を D = M 2^s (最上位の bit を立てたもの) に直し、v = floor((2^128 - 1) / D) の下 64 bit を使う。
// 法が 2^63 以上なら s = 0 で、積をそのまま還元できる (今の首位の div2by164 と同じ式)。2^63 未満のときだけ積を
// s だけずらしてから還元する。mul は s = 0 かどうかで 1 回分岐するが、法が定数のときはコンパイラが畳む。
// 今の Library の MP_D2B1_1 と MP_D2B1_2 の 2 つを、この 1 つでまかなう。
class Div2By1Mod64 {
 using u64= mod64_internal::u64;
 using u128= mod64_internal::u128;
 u64 m_, d_, v_;
 int s_;
 // 法の約束を、シフトと割り算の前に確かめる。
 static constexpr u64 normalized(u64 m) {
  assert(1 <= m);
  return m << std::countl_zero(m);
 }
 public:
 constexpr Div2By1Mod64(u64 m): m_(m), d_(normalized(m)), v_(u64(u128(-1) / d_)), s_(std::countl_zero(m)) {}
 constexpr u64 mod() const { return m_; }
 // n を 0 以上 M 未満に直す。値はそのままの数で持つので、from は恒等にある。
 [[gnu::always_inline]] constexpr u64 to(u64 n) const { return n % m_; }
 [[gnu::always_inline]] constexpr u64 from(u64 a) const { return a; }
 // M 未満の値どうしの積。l と r は M 未満で、結果も M 未満。
 [[gnu::always_inline]] constexpr u64 mul(u64 l, u64 r) const {
  const u128 n= u128(l) * r;
  return s_ ? rem_shift(n) : rem_top(n);
 }
 // M 未満の値どうしの和と差。結果も M 未満。和は u64 からあふれうるので、あふれたら先に M を引く。
 // 繰り上がりの判定はマスクで書く。if にすると、法が定数のときに GCC が積のたびの分岐を残し、
 // 一様な入力で当たり外れが半々になる (self/modulo-test/static-2pow64-1 の 1.49 倍の差はこれと見ている)。
 [[gnu::always_inline]] constexpr u64 plus(u64 l, u64 r) const {
  u64 s= l + r;
  s-= m_ & (0 - u64(s < l));
  s-= m_ & (0 - u64(s >= m_));
  return s;
 }
 [[gnu::always_inline]] constexpr u64 diff(u64 l, u64 r) const { return plus(l, m_ - r); }
 // 2M 未満の n を M 未満に直す。
 [[gnu::always_inline]] constexpr u64 norm(u64 n) const { return n >= m_ ? n - m_ : n; }
 constexpr u64 pow(u64 a, u64 e) const {
  u64 r= to(1), b= a;
  for(; e; e>>= 1, b= mul(b, b))
   if(e & 1) r= mul(r, b);
  return r;
 }
 private:
 // 0 <= n < D 2^64 の n の剰余 (D 未満)。s = 0 のとき (法が 2^63 以上)。
 [[gnu::always_inline]] constexpr u64 rem_top(u128 n) const {
  const u128 q= u128(v_) * u64(n >> 64) + n;
  const u64 q1= u64(q >> 64) + 1;
  u64 r= u64(n) - q1 * d_;
  if(r > u64(q)) r+= d_;
  if(r >= d_) r-= d_;
  return r;
 }
 // 一般の s。n を s だけずらしてから同じ還元をし、戻す。0 <= n < M 2^64。
 [[gnu::always_inline]] constexpr u64 rem_shift(u128 n) const {
  n<<= s_;
  const u128 q= u128(v_) * u64(n >> 64) + n;
  const u64 q1= u64(q >> 64) + 1;
  u64 r= u64(n) - q1 * d_;
  if(r > u64(q)) r+= d_;
  if(r >= d_) r-= d_;
  return r >> s_;
 }
};
class RuntimeMod64 {
 using u64= mod64_internal::u64;
 using u128= mod64_internal::u128;
 using i128= mod64_internal::i128;
 using i64= mod64_internal::i64;
 // 法。ZMod<0> と同じく、u32 で持つと配列への書き込みのたびに GCC が読み直すので、u64 で持つ。
 static inline u64 m_= 1;
 static inline u64 inv_= ~u64(0);   // ⌊(2^64 - 1) / m_⌋。m_ <= 2^32 の Barrett 還元に使う
 static inline Div2By1Mod64 br_{1};  // m_ > 2^32 の掛け算の還元。inv_ と br_ は set_mod のたびに作り直す
 u64 v;  // m_ 未満
 template <class T> static u64 conv(T n) {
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
 static u64 mod() { return m_; }
 // 法を決める。1 <= m < 2^63。それまでに作った値は使えなくなる。
 static void set_mod(u64 m) {
  assert(1 <= m && m < (u64(1) << 63));
  m_= m, inv_= ~u64(0) / m, br_= Div2By1Mod64(m);
 }
 constexpr RuntimeMod64(): v(0) {}
 template <class T, std::enable_if_t<std::is_integral_v<T>, int> = 0> RuntimeMod64(T n): v(conv(n)) {}
 // mod() 未満の x を、還元しないでそのまま値にする。畳み込みの核が、法で割った余りを組む所で使う。
 static constexpr RuntimeMod64 raw(u64 x) {
  RuntimeMod64 r;
  r.v= x;
  return r;
 }
 constexpr u64 val() const { return v; }
 [[gnu::always_inline]] RuntimeMod64& operator+=(RuntimeMod64 r) { return v+= r.v, v= v >= m_ ? v - m_ : v, *this; }
 [[gnu::always_inline]] RuntimeMod64& operator-=(RuntimeMod64 r) { return v= v < r.v ? v + (m_ - r.v) : v - r.v, *this; }
 // m_ <= 2^32 なら積は 64 bit に収まる。q = ⌊x inv_ / 2^64⌋ は ⌊x / m_⌋ か その 1 小さい値なので、引くのは 1 回で済む。
 // x64 では割り算命令 (__umodti3) より速く、CPU による差も小さい。
 [[gnu::always_inline]] RuntimeMod64& operator*=(RuntimeMod64 r) {
  if(m_ <= (u64(1) << 32)) {
   const u64 x= v * r.v, y= x - u64((u128(x) * inv_) >> 64) * m_;
   v= y >= m_ ? y - m_ : y;
  } else v= br_.mul(v, r.v);
  return *this;
 }
 [[gnu::always_inline]] RuntimeMod64& operator/=(RuntimeMod64 r) { return *this*= r.inv(); }
 [[gnu::always_inline]] RuntimeMod64 operator-() const { return RuntimeMod64() - *this; }
 friend RuntimeMod64 operator+(RuntimeMod64 l, RuntimeMod64 r) { return l+= r; }
 friend RuntimeMod64 operator-(RuntimeMod64 l, RuntimeMod64 r) { return l-= r; }
 friend RuntimeMod64 operator*(RuntimeMod64 l, RuntimeMod64 r) { return l*= r; }
 friend RuntimeMod64 operator/(RuntimeMod64 l, RuntimeMod64 r) { return l/= r; }
 friend constexpr bool operator==(RuntimeMod64 l, RuntimeMod64 r) { return l.v == r.v; }
 friend constexpr bool operator!=(RuntimeMod64 l, RuntimeMod64 r) { return l.v != r.v; }
 RuntimeMod64 pow(u64 e) const {
  RuntimeMod64 r(1), b= *this;
  for(; e; e>>= 1, b*= b)
   if(e & 1) r*= b;
  return r;
 }
 // 法と互いに素のときだけ逆元を持つ。互いに素でなければ assert で止まる。
 RuntimeMod64 inv() const {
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
  u128 acc= 0;  // 18 桁ごとに畳むと、畳んだ直後の acc は m < 2^63 で、次の 18 桁で 10^37 < 2^128 まで育つ
  u64 r;
  int cnt= 0;
  for(; i < s.size() && s[i] >= '0' && s[i] <= '9'; ++i) {
   acc= acc * 10 + u64(s[i] - '0');
   if(++cnt == 18) acc%= m, cnt= 0;
  }
  r= u64(acc % m);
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
// 1 <= M < 2^62 の奇数 M の Montgomery。値は 0 以上 2M 未満で持つ。
// 今の Library の MP_Mo64 と同じ式で、mul の結果も 2M 未満、to は任意の u64 を受ける。
// 2M - 2 < 2^63 なので、plus と diff は 2M を法にして 1 回直すだけでよい。
class Montgomery64 {
 using u64= mod64_internal::u64;
 using u128= mod64_internal::u128;
 u64 m_, iv_, r2_;
 // 法の約束を、割り算の前に確かめる。
 static constexpr u64 r2_of(u64 m) {
  assert(1 <= m && m < (u64(1) << 62) && (m & 1));
  return u64(-u128(m) % m);
 }
 public:
 constexpr Montgomery64(u64 m): m_(m), iv_(inv_gcd_internal::inv64(m)), r2_(r2_of(m)) {}
 constexpr u64 mod() const { return m_; }
 // n を Montgomery の表現 (0 以上 2M 未満) に移す。
 [[gnu::always_inline]] constexpr u64 to(u64 n) const { return reduce(u128(n) * r2_); }
 // 表現の a (2M 未満) を 0 以上 M 未満の値に戻す。
 [[gnu::always_inline]] constexpr u64 from(u64 a) const { const u64 r= reduce(a); return r >= m_ ? r - m_ : r; }
 // 表現の値どうしの積。l と r は 2M 未満で、結果も 2M 未満。
 [[gnu::always_inline]] constexpr u64 mul(u64 l, u64 r) const { return reduce(u128(l) * r); }
 // 2M 未満の値どうしの和と差。結果も 2M 未満。
 [[gnu::always_inline]] constexpr u64 plus(u64 l, u64 r) const { const u64 s= l + r; return s < (m_ << 1) ? s : s - (m_ << 1); }
 [[gnu::always_inline]] constexpr u64 diff(u64 l, u64 r) const { const u64 s= l - r; return s >> 63 ? s + (m_ << 1) : s; }
 // 2M 未満の n を M 未満に直す。
 [[gnu::always_inline]] constexpr u64 norm(u64 n) const { return n >= m_ ? n - m_ : n; }
 // 表現の a の e 乗。結果も表現のまま。
 constexpr u64 pow(u64 a, u64 e) const {
  u64 r= to(1), b= a;
  for(; e; e>>= 1, b= mul(b, b))
   if(e & 1) r= mul(r, b);
  return r;
 }
 private:
 // 0 <= w < M 2^64 の w の還元。結果は 2M 未満。
 [[gnu::always_inline]] constexpr u64 reduce(u128 w) const { return u64(w >> 64) + m_ - u64((u128(u64(w) * iv_) * m_) >> 64); }
};
// 旧い名前。置いたときからある提出が書き換えなしで組めるように別名で残す。
using Div2By164= Div2By1Mod64;
