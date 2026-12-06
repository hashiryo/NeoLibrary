#pragma once
#include <bit>
#include <cassert>
// 法を固定した還元の道具の u32 版。法は 2^32 未満で、値は u32 のまま持つ。
// mod64.hpp の道具は値と積を 64 bit で持つので、2^32 未満の法では積が 64 bit のまま鎖が長くなる。
// u32 のまま持てば積が 32 bit で済み、2^30〜2^32 の法では鎖が短くなる。2^30 未満の法は ZMod があるので、
// こちらは 2^30 以上を主に使う。今の Library では MP_Mo32 (奇数の Montgomery) と MP_Na (Barrett) が
// この範囲を受けてきた。
// Plantard32 は奇数の法を 1 <= M <= 2^32/phi (2654435769) で受け、Div2By1Mod32 は 2^32 未満のすべての法
// (偶数も合成数もよい) を受ける。どちらも Montgomery64 と Div2By1Mod64 と同じ口
// (mod、to、from、mul、plus、diff、norm、pow) を持ち、値は 0 以上 M 未満で持つ。
namespace mod32_internal {
using u32= unsigned;
using u64= unsigned long long;
using u128= unsigned __int128;
}
// 1 <= M <= 2^32/phi (2654435769) の奇数 M の Plantard。値は M 未満で持ち、u32 で表す。
// 還元は -(l r) 2^-64 mod M を返すので、値は -x 2^64 mod M の表現で持つ (ZMod の fixed() の Plantard と同じ)。
// 2^64 の積の下位 32 bit を 1 で埋めてから M を掛け、上位 64 bit を取ると、値が M 未満で出てくる。
// 偶数は 2^64 で割った逆元を持てないので受けない。M が 2^32/phi を超えると、この式の結果が M 以上になりうる。
class Plantard32 {
 using u32= mod32_internal::u32;
 using u64= mod32_internal::u64;
 using u128= mod32_internal::u128;
 // floor(2^32 / phi) (phi は黄金比)。Plantard の還元が M 未満を返す上限。
 static constexpr u32 max_mod= 2654435769u;
 u32 m_, r2_;
 u64 iv_;
 // M^{-1} mod 2^64。Newton の方法で 6 回倍精度を上げる。
 static constexpr u64 inv64(u64 n) {
  u64 x= 1;
  for (int i= 0; i < 6; ++i) x*= 2 - x * n;
  return x;
 }
 // 2^128 mod M。法の約束を、割り算の前に確かめる。
 static constexpr u32 r2_of(u32 m) {
  assert(1 <= m && (m & 1) && m <= max_mod);
  return u32(-u128(m) % m);
 }
 public:
 constexpr Plantard32(u32 m): m_(m), r2_(r2_of(m)), iv_(inv64(m)) {}
 constexpr u32 mod() const { return m_; }
 // n を表現 (M 未満) に移す。n は任意の u32。
 [[gnu::always_inline]] constexpr u32 to(u32 n) const { return mul(n % m_, r2_); }
 // 表現の a を 0 以上 M 未満の値に戻す。
 [[gnu::always_inline]] constexpr u32 from(u32 a) const { return reduce(a); }
 // 表現の値どうしの積。l と r は M 未満で、結果も M 未満。
 [[gnu::always_inline]] constexpr u32 mul(u32 l, u32 r) const { return reduce(u64(l) * r); }
 // M 未満の値どうしの和と差。結果も M 未満。M が 2^31 を超えると u32 の和があふれるので、
 // u64 で和を取ってから、M 以上なら M を 1 回引く。l + r < 2M なので、引くのは高々 1 回。
 [[gnu::always_inline]] constexpr u32 plus(u32 l, u32 r) const {
  const u64 s= u64(l) + r;
  return u32(s < m_ ? s : s - m_);
 }
 [[gnu::always_inline]] constexpr u32 diff(u32 l, u32 r) const { return plus(l, m_ - r); }
 // 2M 未満の n を M 未満に直す。
 [[gnu::always_inline]] constexpr u32 norm(u32 n) const { return n >= m_ ? n - m_ : n; }
 // 表現の a の e 乗。結果も表現のまま。
 constexpr u32 pow(u32 a, u64 e) const {
  u32 r= to(1), b= a;
  for(; e; e>>= 1, b= mul(b, b))
   if(e & 1) r= mul(r, b);
  return r;
 }
 private:
 // 0 <= w < 2^64 の w の還元。結果は M 未満。w は M^2 未満 (M < 2^32/phi) で使う。
 [[gnu::always_inline]] constexpr u32 reduce(u64 w) const { return u32((u128((w * iv_) | u64(0xffffffff)) * m_) >> 64); }
};
// 1 <= M < 2^32 の任意の法 (偶数も合成数もよい) M の div2by1 (Granlund–Montgomery)。値は M 未満で持つ。
// 法を D = M 2^s (最上位の bit を立てたもの) に直し、v = floor((2^64 - 1) / D) の下 32 bit を使う。
// 法が 2^31 以上なら s = 0 で、積をそのまま還元できる。2^31 未満のときだけ積を s だけずらしてから還元する。
// mul は s = 0 かどうかで 1 回分岐するが、法が定数のときはコンパイラが畳む。
class Div2By1Mod32 {
 using u32= mod32_internal::u32;
 using u64= mod32_internal::u64;
 u32 m_, d_, v_;
 int s_;
 // 法の約束を、シフトと割り算の前に確かめる。
 static constexpr u32 normalized(u32 m) {
  assert(1 <= m);
  return m << std::countl_zero(m);
 }
 public:
 constexpr Div2By1Mod32(u32 m): m_(m), d_(normalized(m)), v_(u32(u64(-1) / normalized(m))), s_(std::countl_zero(m)) {}
 constexpr u32 mod() const { return m_; }
 // n を 0 以上 M 未満に直す。値はそのままの数で持つので、from は恒等にある。
 [[gnu::always_inline]] constexpr u32 to(u32 n) const { return n % m_; }
 [[gnu::always_inline]] constexpr u32 from(u32 a) const { return a; }
 // M 未満の値どうしの積。l と r は M 未満で、結果も M 未満。
 [[gnu::always_inline]] constexpr u32 mul(u32 l, u32 r) const {
  const u64 n= u64(l) * r;
  return s_ ? rem_shift(n) : rem_top(n);
 }
 // M 未満の値どうしの和と差。結果も M 未満。M が 2^31 を超えると u32 の和があふれるので、
 // u64 で和を取ってから、M 以上なら M を 1 回引く (Plantard32 と同じ)。
 [[gnu::always_inline]] constexpr u32 plus(u32 l, u32 r) const {
  const u64 s= u64(l) + r;
  return u32(s < m_ ? s : s - m_);
 }
 [[gnu::always_inline]] constexpr u32 diff(u32 l, u32 r) const { return plus(l, m_ - r); }
 // 2M 未満の n を M 未満に直す。
 [[gnu::always_inline]] constexpr u32 norm(u32 n) const { return n >= m_ ? n - m_ : n; }
 constexpr u32 pow(u32 a, u64 e) const {
  u32 r= to(1), b= a;
  for(; e; e>>= 1, b= mul(b, b))
   if(e & 1) r= mul(r, b);
  return r;
 }
 private:
 // 0 <= n < D 2^32 の n の剰余 (D 未満)。s = 0 のとき (法が 2^31 以上)。
 [[gnu::always_inline]] constexpr u32 rem_top(u64 n) const {
  const u64 q= u64(v_) * u32(n >> 32) + n;
  const u32 q1= u32(q >> 32) + 1;
  u32 r= u32(n) - q1 * d_;
  if(r > u32(q)) r+= d_;
  if(r >= d_) r-= d_;
  return r;
 }
 // 一般の s。n を s だけずらしてから同じ還元をし、戻す。0 <= n < M 2^32。
 [[gnu::always_inline]] constexpr u32 rem_shift(u64 n) const {
  n<<= s_;
  const u64 q= u64(v_) * u32(n >> 32) + n;
  const u32 q1= u32(q >> 32) + 1;
  u32 r= u32(n) - q1 * d_;
  if(r > u32(q)) r+= d_;
  if(r >= d_) r-= d_;
  return r >> s_;
 }
};
