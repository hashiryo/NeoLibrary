#pragma once
#include <cassert>
#include <cstdint>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/nt/inv_gcd.hpp"
// 法が互いに素でない連立合同式 x ≡ r_i (mod m_i) (0 <= i < n) を解く。
//
// chinese_remainder は、解 x (0 <= x < lcm) と lcm を返す。lcm が 2^64 未満のときだけ使える。
// chinese_remainder_mod は、x と lcm を法 out で返す (Garner の形)。lcm がいくら大きくてもよい。
// どちらも解が無ければ std::nullopt を返す。
//
// 解を 1 本ずつ足すとき、x を法 lcm で持っていれば (r_i - x) / g が作れるが、x を法 out でしか持たないと、
// 次に足す法 m_i で割った余りが分からない。そこで chinese_remainder_mod は、x と lcm を「まだ使っていない法」
// それぞれで割った余りを覚えておき、1 本足すたびにその全部を更新する。時間は O(n^2)、記憶は O(n)。
// 法がすべて 2^32 未満で out も 2^32 未満のときは、積が 64 bit に収まる道を通す。
namespace chinese_remainder_internal {
using u64= unsigned long long;
using u128= unsigned __int128;

constexpr u64 gcd64(u64 a, u64 b) {
 while(b) {
  const u64 t= a % b;
  a= b, b= t;
 }
 return a;
}
// v mod m。v が負でも 0 <= 戻り値 < m にする。
template <class T> constexpr u64 residue(T v, u64 m) {
 if constexpr(std::is_signed_v<T>) {
  const long long r= (long long)(v % (long long)m);
  return u64(r < 0 ? r + (long long)m : r);
 } else {
  return u64(v) % m;
 }
}
// 法 m を取り出す。1 以上であることを確かめる。std::modulus と名前がぶつかるので、呼ぶ所は修飾する。
template <class T> constexpr u64 modulus(T v) {
 if constexpr(std::is_signed_v<T>) {
  assert(v > 0);
  return u64(v);
 } else {
  assert(v >= 1);
  return u64(v);
 }
}
// a * b mod m。SMALL のときは a, b, m が 2^32 未満で、積が 64 bit に収まる。
template <bool SMALL> constexpr u64 mul_mod(u64 a, u64 b, u64 m) {
 if constexpr(SMALL) return a * b % m;
 else return u64(u128(a) * b % m);
}
// (a + b) mod m (a, b < m)。
template <bool SMALL> constexpr u64 add_mod(u64 a, u64 b, u64 m) {
 if constexpr(SMALL) return a + b >= m ? a + b - m : a + b;
 else return u64((u128(a) + b) % m);
}
// (a - b) mod m (a, b < m)。
constexpr u64 sub_mod(u64 a, u64 b, u64 m) { return a >= b ? a - b : a + (m - b); }

// 解 x (0 <= x < lcm) と lcm を返す。lcm が 2^64 以上になるなら std::nullopt。
template <class T> constexpr std::optional<std::pair<u64, u64>> solve_exact(const T* r, const T* m, int n) {
 u64 len= 1, x= 0;
 for(int i= 0; i < n; ++i) {
  const u64 mi= chinese_remainder_internal::modulus(m[i]);
  const u64 ri= residue(r[i], mi);
  const u64 lm= len % mi;
  const u64 g= gcd64(lm, mi);  // g = gcd(len, mi)
  const u64 diff= sub_mod(ri, x % mi, mi);  // (ri - x) mod mi
  if(diff % g) return std::nullopt;
  const u64 mq= mi / g;
  u64 t= 0;
  if(mq > 1) {
   const u64 lq= (lm / g) % mq;  // (len / g) mod mq
   const auto [gg, inv]= inv_gcd(lq, mq);
   assert(gg == 1);
   (void)gg;
   t= mul_mod<false>(diff / g % mq, inv, mq);
  }
  const u128 x2= u128(x) + u128(len) * t, l2= u128(len) * mq;
  if(l2 > u64(~0ull)) {
   assert(false && "chinese_remainder: lcm が 2^64 以上になった");
   return std::nullopt;
  }
  x= u64(x2), len= u64(l2);
 }
 return std::pair<u64, u64>{x, len};
}

// 解 x と lcm を法 out で返す。解が無ければ std::nullopt。
template <bool SMALL, class T> std::optional<std::pair<u64, u64>> solve_mod(const T* r, const T* m, int n, u64 out) {
 std::vector<u64> ms(n), xrs(n), lrs(n);
 for(int j= 0; j < n; ++j) ms[j]= modulus(m[j]), xrs[j]= 0, lrs[j]= 1 % ms[j];
 u64 lm= 1 % out, xm= 0;
 for(int i= 0; i < n; ++i) {
  const u64 mi= ms[i];
  const u64 ri= residue(r[i], mi);
  const u64 g= gcd64(lrs[i], mi);  // g = gcd(lcm, mi)
  const u64 diff= sub_mod(ri, xrs[i], mi);
  if(diff % g) return std::nullopt;
  const u64 mq= mi / g;
  u64 t= 0;
  if(mq > 1) {
   const u64 lq= (lrs[i] / g) % mq;  // (lcm / g) mod mq
   const auto [gg, inv]= inv_gcd(lq, mq);
   assert(gg == 1);
   (void)gg;
   t= mul_mod<SMALL>(diff / g % mq, inv, mq);
  }
  xm= add_mod<SMALL>(xm, mul_mod<SMALL>(lm, t, out), out);
  lm= mul_mod<SMALL>(lm, mq % out, out);
  for(int j= i + 1; j < n; ++j) {
   const u64 mj= ms[j];
   xrs[j]= add_mod<SMALL>(xrs[j], mul_mod<SMALL>(lrs[j], t, mj), mj);
   lrs[j]= mul_mod<SMALL>(lrs[j], mq % mj, mj);
  }
 }
 return std::pair<u64, u64>{xm, lm};
}
}  // namespace chinese_remainder_internal

// x ≡ r[i] (mod m[i]) (0 <= i < n) の解 x (0 <= x < lcm) と lcm を返す。
// 解が無いときと、lcm が 2^64 以上になるときは std::nullopt。r[i] は負でもよく、m[i] >= 1 が前提。
template <class T> constexpr std::optional<std::pair<unsigned long long, unsigned long long>>
chinese_remainder(const T* r, const T* m, int n) {
 static_assert(std::is_integral_v<T> && sizeof(T) <= 8);
 assert(n >= 0);
 return chinese_remainder_internal::solve_exact(r, m, n);
}

// x ≡ r[i] (mod m[i]) の解 x と lcm を、法 out で返す (Garner の形)。解が無いときは std::nullopt。
// lcm が 2^64 を超えてもよい。最小の正整数解は、すべての r[i] が 0 のとき lcm、それ以外は x なので、
// 呼ぶ側で (x, lcm) から作れる。
template <class T> std::optional<std::pair<unsigned long long, unsigned long long>>
chinese_remainder_mod(const T* r, const T* m, int n, unsigned long long out) {
 using namespace chinese_remainder_internal;
 using chinese_remainder_internal::u64;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
 static_assert(std::is_integral_v<T> && sizeof(T) <= 8);
 assert(n >= 0 && out >= 1);
 bool small= out < (u64(1) << 32);
 for(int i= 0; i < n && small; ++i) small= chinese_remainder_internal::modulus(m[i]) < (u64(1) << 32);
 return small ? solve_mod<true>(r, m, n, out) : solve_mod<false>(r, m, n, out);
}
