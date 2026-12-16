#pragma once
// 多倍長整数。桁は u32 で 10^9 進法に持ち (下位の桁から並べる)、符号は別に持つ。
// 積は 3 素数の NTT (crt.hpp の Crt::conv_at) で求め、Garner で u128 に戻してから桁上げする。
// 先に ntt_scalar.hpp を読むと Crt が CrtEngine<NttScalar> になるので、積はスカラーの核で回る
// (Codeforces の 64 KiB 用)。
// 割り算は、除数が短いか商が短いときは Knuth の D、大きいときは Newton 法:
// 正規化した除数の、BASE^(m+K) / b の近似 I を倍々に詰め、q = floor(a I / BASE^(m+K)) を最後に 2、3 回直す。
// 近似は常に真の値を下から押さえるので、直す回数は定数で済む。
// 10^9 進法にしたのは、10 進の入出力が桁数に比例する割り算だけで済むため (2^32 進法だと基数の変換に
// もう 1 回多倍長の割り算が要る)。桁の値は 10^9 未満で、NTT の素数 (最小 880803841) の 2 倍未満なので、
// 法を取るのは 1 回の条件付きの引き算で足りる。
// 積の係数の上界 min(n, m) (10^9 - 1)^2 は 3 素数の積 (約 2^89.2) 未満でなければならないが、
// 10^9 進法では min(n, m) が 2^56 桁まで覆うので、実際の大きさでは気にしなくてよい。
// 10 進の入出力は文字列の構築子と to_string、と 1 トークンを受ける read と out に書き足す write。
// 最大公約数は Lehmer の gcd で、上 3 桁の近似から Euclid の段をまとめて行列にし、小さい数の掛け算と足し算で
// 全体に掛ける (割り算の Euclid より、Fibonacci の隣り合う 2 数 (10^4 桁) で 34 倍速い)。
// 16 進の入出力は基数の変換が要るので、桁を 16^15 (= 2^60、u64 に収まる) の塊に分け、塊の数が
// 2 の冪になるよう上を 0 で埋めて、区間を半分に分けて 16^{15 * 半分} を掛けて足す分割統治 (from_hex) と、
// 16^{15 * 半分} で割って上と下に分ける分割統治 (to_hex) で O(M(n) log n) にする。
// (16^15)^{2^j} の表は変換の中で作り、使い回す。
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <istream>
#include <ostream>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>
#include "neo/base/core/convolve/crt.hpp"
#include "neo/base/core/nt/pow_mod.hpp"

namespace bigint_internal {
using u32= unsigned;
using u64= unsigned long long;
using u128= unsigned __int128;
constexpr u32 BASE= 1000000000;
constexpr int DIG= 9;

// 積に使う 3 素数 (crt_internal::PRIMES の先頭 3 本と同じ)。
constexpr u32 Q0= 998244353, Q1= 897581057, Q2= 880803841;

using pow_mod_internal::pow_mod;
// Garner の定数: Q0^{-1} mod Q1 と (Q0 Q1)^{-1} mod Q2。
constexpr u32 I01= u32(pow_mod(Q0, Q1 - 2, Q1));
constexpr u64 Q0Q1= u64(Q0) * Q1;
constexpr u32 I012= u32(pow_mod(Q0Q1 % Q2, Q2 - 2, Q2));

// 3 つの素数の下の値から、Q0 Q1 Q2 未満の真の値 (積の係数) を戻す。
inline u128 garner3(u32 r0, u32 r1, u32 r2) {
 const u32 c0= r0;
 const u32 c1= u32(u64((r1 + Q1 - c0 % Q1) % Q1) * I01 % Q1);
 const u64 x01= u64(c0) + u64(c1) * Q0;  // < Q0 Q1 < 2^63
 const u32 c2= u32(u64((r2 + Q2 - x01 % Q2) % Q2) * I012 % Q2);
 return u128(x01) + u128(c2) * Q0Q1;
}

inline void trim(std::vector<u32>& v) {
 while (!v.empty() && !v.back()) v.pop_back();
}

inline int cmp_abs(const std::vector<u32>& a, const std::vector<u32>& b) {
 if (a.size() != b.size()) return a.size() < b.size() ? -1 : 1;
 for (int i= int(a.size()); i--;)
  if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
 return 0;
}

inline std::vector<u32> add_abs(const std::vector<u32>& a, const std::vector<u32>& b) {
 const int n= int(a.size()), m= int(b.size()), e= std::max(n, m);
 std::vector<u32> r(e + 1);
 u64 c= 0;
 for (int i= 0; i < e; ++i) {
  const u64 t= c + (i < n ? a[i] : 0) + (i < m ? b[i] : 0);
  r[i]= u32(t >= BASE ? t - BASE : t), c= t >= BASE;
 }
 r[e]= u32(c);
 trim(r);
 return r;
}

// a >= b のとき、a - b を a に書く。
inline void sub_abs_inplace(std::vector<u32>& a, const std::vector<u32>& b) {
 assert(cmp_abs(a, b) >= 0);
 u64 borrow= 0;
 for (size_t i= 0; i < b.size(); ++i) {
  const long long t= (long long)a[i] - b[i] - (long long)borrow;
  if (t < 0) a[i]= u32(t + BASE), borrow= 1;
  else a[i]= u32(t), borrow= 0;
 }
 for (size_t i= b.size(); i < a.size() && borrow; ++i) {
  if (a[i]) a[i]--, borrow= 0;
  else a[i]= BASE - 1;
 }
 assert(!borrow);
 trim(a);
}

inline std::vector<u32> mul_small(const std::vector<u32>& a, u32 m) {
 if (a.empty() || m == 0) return {};
 std::vector<u32> r(a.size() + 1);
 u64 c= 0;
 for (size_t i= 0; i < a.size(); ++i) {
  const u64 t= u64(a[i]) * m + c;
  r[i]= u32(t % BASE), c= t / BASE;
 }
 r[a.size()]= u32(c);
 trim(r);
 return r;
}

inline std::vector<u32> mul_u64(const std::vector<u32>& a, u64 m) {
 // m < 10^18 なので、10^9 進の下と上の 2 桁に分け、u32 を掛ける道を 2 回通す (128 bit の割り算をしない)。
 if (a.empty() || m == 0) return {};
 const u64 m0= m % BASE, m1= m / BASE;
 std::vector<u32> r= mul_small(a, u32(m0));
 if (m1) {
  const std::vector<u32> t= mul_small(a, u32(m1));
  if (r.size() < t.size() + 1) r.resize(t.size() + 1, 0);
  u64 c= 0;
  for (size_t i= 0; i < t.size(); ++i) {
   const u64 x= u64(r[i + 1]) + t[i] + c;
   r[i + 1]= u32(x % BASE), c= x / BASE;
  }
  for (size_t i= t.size() + 1; c;) {
   const u64 x= (i < r.size() ? r[i] : 0) + c;
   if (i < r.size()) r[i]= u32(x % BASE);
   else r.push_back(u32(x % BASE));
   c= x / BASE, ++i;
  }
  trim(r);
 }
 return r;
}

// a を m で割った商。余りは rem に入れる。
inline std::vector<u32> divmod_small(const std::vector<u32>& a, u32 m, u32& rem) {
 std::vector<u32> q(a.size());
 u64 r= 0;
 for (size_t i= a.size(); i--;) {
  const u64 t= r * BASE + a[i];
  q[i]= u32(t / m), r= t % m;
 }
 rem= u32(r);
 trim(q);
 return q;
}

inline std::vector<u32> mul(const std::vector<u32>& a, const std::vector<u32>& b);

// a (n 桁) を b (m 桁) で割った商 q と余り r。n >= m >= 1、b の末尾は 0 でない (Knuth の D)。
inline void knuth_divmod(const u32* a, int n, const u32* b, int m, std::vector<u32>& q, std::vector<u32>& r) {
 if (m == 1) {
  q.assign(n, 0);
  u64 rem= 0;
  for (int i= n; i--;) {
   const u64 t= rem * BASE + a[i];
   q[i]= u32(t / b[0]), rem= t % b[0];
  }
  trim(q), r.assign(1, u32(rem)), trim(r);
  return;
 }
 // 正規化: d = BASE / (b の末尾 + 1)。b の末尾は BASE / 2 以上になる。
 const u32 d= u32(BASE / (u64(b[m - 1]) + 1));
 std::vector<u32> ua(n + 1), ub(m);
 u64 c= 0;
 for (int i= 0; i < n; ++i) {
  const u64 t= u64(a[i]) * d + c;
  ua[i]= u32(t % BASE), c= t / BASE;
 }
 ua[n]= u32(c);
 c= 0;
 for (int i= 0; i < m; ++i) {
  const u64 t= u64(b[i]) * d + c;
  ub[i]= u32(t % BASE), c= t / BASE;
 }
 assert(c == 0 && ub[m - 1] >= BASE / 2);
 q.assign(n - m + 1, 0);
 for (int j= n - m; j >= 0; --j) {
  const u64 num= u64(ua[j + m]) * BASE + ua[j + m - 1];
  u64 qhat= num / ub[m - 1], rhat= num % ub[m - 1];
  while (qhat >= BASE || u128(qhat) * ub[m - 2] > u128(rhat) * BASE + ua[j + m - 2]) {
   --qhat, rhat+= ub[m - 1];
   if (rhat >= BASE) break;
  }
  // ua[j .. j + m] から qhat * ub を引く。
  u64 carry= 0, borrow= 0;
  for (int i= 0; i < m; ++i) {
   const u64 t= qhat * ub[i] + carry;
   carry= t / BASE;
   const u64 lo= t % BASE + borrow;
   if (ua[j + i] < lo) ua[j + i]= u32(u64(ua[j + i]) + BASE - lo), borrow= 1;
   else ua[j + i]-= u32(lo), borrow= 0;
  }
  const u64 top= carry + borrow;
  if (u64(ua[j + m]) < top) {
   // 引きすぎた: qhat を 1 減らして ub を足し戻す (借りで回り込んだ分が戻る)。
   --qhat;
   u64 cc= 0;
   for (int i= 0; i < m; ++i) {
    const u64 t= u64(ua[j + i]) + ub[i] + cc;
    ua[j + i]= u32(t >= BASE ? t - BASE : t), cc= t >= BASE;
   }
   ua[j + m]= u32((u64(ua[j + m]) + cc) % BASE);
  } else {
   ua[j + m]= u32(u64(ua[j + m]) - top);
  }
  q[j]= u32(qhat);
 }
 // 余りは ua を d で割ったもの (割り切れる)。
 r.assign(m, 0);
 u64 rem= 0;
 for (int i= m; i--;) {
  const u64 t= rem * BASE + ua[i];
  r[i]= u32(t / d), rem= t % d;
 }
 assert(rem == 0);
 trim(q), trim(r);
}

// b は正規化済み (m 桁、末尾は BASE/2 以上)。floor(BASE^(m+K) / b) を K + 1 桁で返す。
// 2 段に分ける。
// 1. 作業の桁で倍々に詰める。x ≈ BASE^(m+p)/b を、E = BASE^(m+p) - b x (>= 0) として
//      x <- x BASE^p + floor(E x / BASE^m)
//    で p = 1, 2, 4, ... と倍にする (掛けるのは m x (p + 1) と (m + p) x (p + 1) で軽い)。
//    この形の誤差 e は e <- (b/BASE^m) e^2 + 1 で、b/BASE^m が 1/2 以上だと不動点が無く、段を重ねると
//    少しずつ膨らむ。p が半分まで来たら 2 に移る (絶対の誤差は p 桁の尺度で 1 桁分に収まっている)。
// 2. 答えの桁で 2 回詰める。I = x BASE^(K-p) から、E = BASE^(m+K) - b I、I += floor(E I / BASE^(m+K))。
//    切り捨ての 1 が答えの 1 桁分にしかならないので、誤差 e は e <- e^2 / (BASE^(m+K)/b) + 1 になり、
//    1 段で 1、2 に収まる (1 の相対誤差は BASE^(-p) 以下なので、最初の 1 段でほぼ 0 になる)。
//    こちらは全体の積を 2 回払うが、2 段で済む。
inline std::vector<u32> reciprocal(const u32* b, int m, int K) {
 std::vector<u32> dividend(m + 2, 0), x, rr;
 dividend[m + 1]= 1;  // BASE^(m+1)
 knuth_divmod(dividend.data(), m + 2, b, m, x, rr);  // x = floor(BASE^(m+1) / b) (2 桁)
 const std::vector<u32> bb(b, b + m);
 int p= 1;
 while (2 * p < K + 1) {
  std::vector<u32> E(m + p + 1, 0), prod= mul(bb, x);
  E[m + p]= 1;
  sub_abs_inplace(E, prod);  // E = BASE^(m+p) - b x >= 0
  std::vector<u32> T= mul(E, x);
  T.erase(T.begin(), T.begin() + std::min<int>(m, int(T.size())));
  x.insert(x.begin(), p, 0);
  x= add_abs(x, T);
  p*= 2;
 }
 std::vector<u32> I= x;
 I.insert(I.begin(), K - p, 0);  // I = x BASE^(K-p) (K >= p)
 std::vector<u32> target(m + K + 1, 0);
 target[m + K]= 1;
 for (int it= 0; it < 2; ++it) {
  std::vector<u32> prod= mul(bb, I);
  assert(cmp_abs(target, prod) >= 0);  // I は真の値を超えない
  std::vector<u32> E= target;
  sub_abs_inplace(E, prod);
  std::vector<u32> W= mul(E, I);
  W.erase(W.begin(), W.begin() + std::min<int>(m + K, int(W.size())));
  I= add_abs(I, W);
 }
 trim(I);
 return I;
}

inline std::vector<u32> mul(const std::vector<u32>& a, const std::vector<u32>& b) {
 const int n= int(a.size()), m= int(b.size());
 if (n == 0 || m == 0) return {};
 if (std::min(n, m) <= 64) {
  std::vector<u128> c(n + m);
  for (int i= 0; i < n; ++i)
   for (int j= 0; j < m; ++j) c[i + j]+= u128(a[i]) * b[j];
  std::vector<u32> r(n + m);
  u128 carry= 0;
  for (int i= 0; i < n + m; ++i) {
   const u128 t= c[i] + carry;
   r[i]= u32(t % BASE), carry= t / BASE;
  }
  assert(carry == 0);
  trim(r);
  return r;
 }
 const int sz= n + m - 1;
 std::vector<u32> xa(n), xb(m), rs(std::size_t(3) * sz);
 auto conv= [&]<u32 P>(u32* out) {
  for (int i= 0; i < n; ++i) xa[i]= a[i] >= P ? a[i] - P : a[i];
  for (int i= 0; i < m; ++i) xb[i]= b[i] >= P ? b[i] - P : b[i];
  Crt::template conv_at<P>(xa.data(), n, xb.data(), m, sz, out);
 };
 conv.template operator()<Q0>(rs.data());
 conv.template operator()<Q1>(rs.data() + sz);
 conv.template operator()<Q2>(rs.data() + 2 * sz);
 std::vector<u32> r(n + m);
 u128 carry= 0;
 for (int i= 0; i < sz; ++i) {
  const u128 t= garner3(rs[i], rs[sz + i], rs[2 * sz + i]) + carry;
  r[i]= u32(t % BASE), carry= t / BASE;
 }
 for (int i= sz; carry; ++i) r[i]= u32(carry % BASE), carry/= BASE;
 trim(r);
 return r;
}

// a / b の商と余り (どちらも非負)。a >= b >= 1 で、b の末尾は 0 でない。
inline void divmod_pos(const std::vector<u32>& a, const std::vector<u32>& b, std::vector<u32>& q, std::vector<u32>& r) {
 const int n0= int(a.size()), m0= int(b.size());
 if (m0 <= 512 || n0 - m0 + 1 <= 24) {
  knuth_divmod(a.data(), n0, b.data(), m0, q, r);
  return;
 }
 // Newton 法。正規化して逆数の近似を作り、q を求めてから最後に直す。
 const u32 d= u32(BASE / (u64(b[m0 - 1]) + 1));
 const std::vector<u32> A= mul_small(a, d), B= mul_small(b, d);
 const int n= int(A.size()), m= int(B.size()), K= n - m + 1;
 if (m <= 24 || K <= 24) {
  knuth_divmod(A.data(), n, B.data(), m, q, r);
  // 余りは d 倍されている。
  u32 z;
  r= divmod_small(r, d, z);
  assert(z == 0);
  return;
 }
 const std::vector<u32> I= reciprocal(B.data(), m, K);
 std::vector<u32> P= mul(A, I);
 P.erase(P.begin(), P.begin() + std::min<int>(m + K, int(P.size())));  // floor(A I / BASE^(m+K))
 q= std::move(P);
 trim(q);
 std::vector<u32> qb= mul(q, B);
 const std::vector<u32> one(1, 1);
 while (cmp_abs(A, qb) < 0) sub_abs_inplace(q, one), sub_abs_inplace(qb, B);
 std::vector<u32> rem= A;
 sub_abs_inplace(rem, qb);
 while (cmp_abs(rem, B) >= 0) q= add_abs(q, one), sub_abs_inplace(rem, B);
 // rem は d 倍されているので、d で割って戻す。
 u32 z;
 r= divmod_small(rem, d, z);
 assert(z == 0);
}

using i128= __int128;
// A a + B b の絶対値 (A, B は i128 だが、下の Lehmer では 2^59 未満の値だけを渡す)。
// Euclid の段をまとめて掛けたもので、結果は非負になる。
inline std::vector<u32> lin_comb(const std::vector<u32>& a, i128 A, const std::vector<u32>& b, i128 B) {
 const auto absv= [](i128 x) { return u64(x < 0 ? -x : x); };
 std::vector<u32> x= mul_u64(a, absv(A)), y= mul_u64(b, absv(B));
 if ((A < 0) == (B < 0)) return add_abs(x, y);
 if (cmp_abs(x, y) >= 0) {
  sub_abs_inplace(x, y);
  return x;
 }
 sub_abs_inplace(y, x);
 return y;
}
// 2 桁以下の数の u64 の値。
inline u64 to_u64_2(const std::vector<u32>& a) { return a.size() == 2 ? u64(a[1]) * BASE + a[0] : a.empty() ? 0 : a[0]; }
// u64 の値の桁。
inline std::vector<u32> from_u64(u64 x) {
 std::vector<u32> r;
 for (; x; x/= BASE) r.push_back(u32(x % BASE));
 return r;
}
// |a| と |b| の最大公約数 (Lehmer の gcd)。上 3 桁 (10 進 27 桁) の近似で Euclid の商を続けて求め、2x2 の
// 整数行列にまとめてから全体に掛ける。割り算の Euclid だと、Fibonacci の隣り合う 2 数 (10^4 桁) で 47850 回の
// 多倍長の割り算が要るが、この形なら 500 回ほどの、小さい数 (2^59 未満) を掛けて足すだけの道になる。
inline std::vector<u32> gcd_lehmer(std::vector<u32> a, std::vector<u32> b) {
 if (cmp_abs(a, b) < 0) std::swap(a, b);
 while (!b.empty()) {
  if (b.size() <= 2) {  // b < 10^18。1 回割ってから 64 bit の Euclid で終える。
   std::vector<u32> q, r;
   divmod_pos(a, b, q, r);
   u64 x= to_u64_2(b), y= to_u64_2(r);
   while (y) {
    const u64 t= x % y;
    x= y, y= t;
   }
   return from_u64(x);
  }
  if (a.size() > b.size()) {  // 桁数が違うと上の桁が同じ重みにならないので、まず 1 回割る。
   std::vector<u32> q, r;
   divmod_pos(a, b, q, r);
   a= std::move(b), b= std::move(r);
   continue;
  }
  const int k= int(b.size());
  u128 xd= u128(u64(a[k - 1]) * BASE + a[k - 2]), yd= u128(u64(b[k - 1]) * BASE + b[k - 2]);
  if (k >= 3) xd= xd * BASE + a[k - 3], yd= yd * BASE + b[k - 3];
  // (Xd, Yd) は近似の組、(A, B, C, D) はここまでの段をまとめた行列。1 段は (Xd, Yd) -> (Yd, Xd - w Yd)。
  u128 Xd= xd, Yd= yd;
  i128 A= 1, B= 0, C= 0, D= 1;
  constexpr i128 LIM= i128(1) << 59;
  while (true) {
   const i128 p1= i128(Xd) + A, q1= i128(Yd) + C, p2= i128(Xd) + B, q2= i128(Yd) + D;
   if (p1 <= 0 || p2 <= 0 || q1 <= 0 || q2 <= 0) break;
   const u128 w1= u128(p1) / u128(q1), w2= u128(p2) / u128(q2);
   if (w1 != w2 || w1 == 0) break;  // 商が食い違えば、ここまでが本物の段と同じ
   const i128 w= i128(w1), nY= i128(Xd) - w * i128(Yd);
   if (nY < 0) break;  // 近似がずれた。ここまでで止める (行列は本物の段のまま)
   const i128 nA= C, nB= D, nC= A - w * C, nD= B - w * D;
   A= nA, B= nB, C= nC, D= nD;
   Xd= Yd, Yd= u128(nY);
   if (A > LIM || A < -LIM || B > LIM || B < -LIM || C > LIM || C < -LIM || D > LIM || D < -LIM) break;
  }
  if (B == 0) {  // 1 段も進めなかった。本物の割り算を 1 回する。
   std::vector<u32> q, r;
   divmod_pos(a, b, q, r);
   a= std::move(b), b= std::move(r);
  } else {
   std::vector<u32> na= lin_comb(a, A, b, B), nb= lin_comb(a, C, b, D);
   a= std::move(na), b= std::move(nb);
  }
 }
 return a;
}
}  // namespace bigint_internal

// 多倍長整数。符号と 10^9 進の桁 (下位から、末尾に 0 を置かない) を持つ。0 の符号は正。
// 除算は C++ と同じ切り捨てで、余りの符号は割られる数に合わせる。
struct BigInt {
 using u32= bigint_internal::u32;
 bool neg= false;
 std::vector<u32> d;

 BigInt()= default;
 template <class T> requires std::is_integral_v<T> BigInt(T v) {
  unsigned long long x;
  if constexpr (std::is_signed_v<T>) {
   if (v < 0) neg= true, x= 0ull - (unsigned long long)v;
   else x= (unsigned long long)v;
  } else {
   x= (unsigned long long)v;
  }
  for (; x; x/= bigint_internal::BASE) d.push_back(u32(x % bigint_internal::BASE));
 }
 explicit BigInt(const std::string& s) {
  int p= 0, e= int(s.size());
  for (; p < e && (s[p] == '-' || s[p] == '+'); ++p)
   if (s[p] == '-') neg= !neg;
  while (p < e && s[p] == '0') ++p;
  const int L= e - p;
  d.resize((L + bigint_internal::DIG - 1) / bigint_internal::DIG);
  for (int i= 0; i < int(d.size()); ++i) {
   const int hi= e - i * bigint_internal::DIG, lo= std::max(p, hi - bigint_internal::DIG);
   u32 x= 0;
   for (int j= lo; j < hi; ++j) x= x * 10 + u32(s[j] - '0');
   d[i]= x;
  }
  bigint_internal::trim(d);
  if (d.empty()) neg= false;
 }
 // 10 進の文字列から。文字列の構築子と同じく、符号 ('+' と '-' を複数でも) を受け、先頭の 0 は無視する。
 static BigInt read(std::string_view s) {
  BigInt r;
  int p= 0, e= int(s.size());
  for (; p < e && (s[p] == '-' || s[p] == '+'); ++p)
   if (s[p] == '-') r.neg= !r.neg;
  while (p < e && s[p] == '0') ++p;
  const int L= e - p;
  r.d.resize((L + bigint_internal::DIG - 1) / bigint_internal::DIG);
  for (int i= 0; i < int(r.d.size()); ++i) {
   const int hi= e - i * bigint_internal::DIG, lo= std::max(p, hi - bigint_internal::DIG);
   u32 x= 0;
   for (int j= lo; j < hi; ++j) x= x * 10 + u32(s[j] - '0');
   r.d[i]= x;
  }
  bigint_internal::trim(r.d);
  if (r.d.empty()) r.neg= false;
  return r;
 }
 std::string to_string() const {
  if (d.empty()) return "0";
  std::string s;
  if (neg) s.push_back('-');
  s+= std::to_string(d.back());
  char buf[bigint_internal::DIG];
  for (int i= int(d.size()) - 1; i-- > 0;) {
   u32 x= d[i];
   for (int j= bigint_internal::DIG; j--; x/= 10) buf[j]= char('0' + x % 10);
   s.append(buf, bigint_internal::DIG);
  }
  return s;
 }
 // 10 進で out の後ろに書き足す。to_string と同じ形。
 void write(std::string& out) const {
  if (d.empty()) {
   out.push_back('0');
   return;
  }
  if (neg) out.push_back('-');
  out+= std::to_string(d.back());
  char buf[bigint_internal::DIG];
  for (int i= int(d.size()) - 1; i-- > 0;) {
   u32 x= d[i];
   for (int j= bigint_internal::DIG; j--; x/= 10) buf[j]= char('0' + x % 10);
   out.append(buf, bigint_internal::DIG);
  }
 }
 static BigInt from_hex(std::string_view s);
 std::string to_hex() const;
 bool is_zero() const { return d.empty(); }
 void normalize() {
  bigint_internal::trim(d);
  if (d.empty()) neg= false;
 }
 BigInt abs() const {
  BigInt r= *this;
  r.neg= false;
  return r;
 }
 BigInt operator-() const {
  BigInt r= *this;
  if (!r.d.empty()) r.neg= !r.neg;
  return r;
 }
 friend int cmp(const BigInt& a, const BigInt& b) {
  if (a.neg != b.neg) return a.neg ? -1 : 1;
  const int c= bigint_internal::cmp_abs(a.d, b.d);
  return a.neg ? -c : c;
 }
 friend bool operator==(const BigInt& a, const BigInt& b) { return a.neg == b.neg && a.d == b.d; }
 friend bool operator!=(const BigInt& a, const BigInt& b) { return !(a == b); }
 friend bool operator<(const BigInt& a, const BigInt& b) { return cmp(a, b) < 0; }
 friend bool operator>(const BigInt& a, const BigInt& b) { return cmp(a, b) > 0; }
 friend bool operator<=(const BigInt& a, const BigInt& b) { return cmp(a, b) <= 0; }
 friend bool operator>=(const BigInt& a, const BigInt& b) { return cmp(a, b) >= 0; }
 friend BigInt operator+(const BigInt& a, const BigInt& b) {
  using namespace bigint_internal;
  BigInt r;
  if (a.neg == b.neg) {
   r.d= add_abs(a.d, b.d), r.neg= a.neg;
  } else if (cmp_abs(a.d, b.d) >= 0) {
   r.d= a.d, sub_abs_inplace(r.d, b.d), r.neg= a.neg;
  } else {
   r.d= b.d, sub_abs_inplace(r.d, a.d), r.neg= b.neg;
  }
  if (r.d.empty()) r.neg= false;
  return r;
 }
 friend BigInt operator-(const BigInt& a, const BigInt& b) { return a + (-b); }
 friend BigInt operator*(const BigInt& a, const BigInt& b) {
  BigInt r;
  r.d= bigint_internal::mul(a.d, b.d);
  r.neg= !r.d.empty() && (a.neg != b.neg);
  return r;
 }
 // 商と余り (切り捨て)。b は 0 でないこと。
 friend void divmod(const BigInt& a, const BigInt& b, BigInt& q, BigInt& r) {
  using namespace bigint_internal;
  assert(!b.d.empty());
  if (a.d.empty()) {
   q= BigInt(), r= BigInt();
   return;
  }
  if (cmp_abs(a.d, b.d) < 0) {
   q= BigInt(), r= a;
   return;
  }
  divmod_pos(a.d, b.d, q.d, r.d);
  q.neg= !q.d.empty() && (a.neg != b.neg), r.neg= !r.d.empty() && a.neg;
 }
 friend BigInt operator/(const BigInt& a, const BigInt& b) {
  BigInt q, r;
  divmod(a, b, q, r);
  return q;
 }
 friend BigInt operator%(const BigInt& a, const BigInt& b) {
  BigInt q, r;
  divmod(a, b, q, r);
  return r;
 }
 // |a| と |b| の最大公約数。符号は付けない (gcd(0, 0) = 0)。Lehmer の gcd で、上 3 桁の近似から
 // 商をまとめて求め、小さい数 (2^59 未満) の掛け算と足し算の形で全体に掛ける。
 friend BigInt gcd(const BigInt& a, const BigInt& b) {
  BigInt r;
  r.d= bigint_internal::gcd_lehmer(a.d, b.d);
  return r;
 }
 BigInt& operator+=(const BigInt& b) { return *this= *this + b; }
 BigInt& operator-=(const BigInt& b) { return *this= *this - b; }
 BigInt& operator*=(const BigInt& b) { return *this= *this * b; }
 BigInt& operator/=(const BigInt& b) { return *this= *this / b; }
 BigInt& operator%=(const BigInt& b) { return *this= *this % b; }
 friend std::ostream& operator<<(std::ostream& os, const BigInt& v) {
  std::string s;
  v.write(s);
  return os << s;
 }
 friend std::istream& operator>>(std::istream& is, BigInt& v) {
  std::string s;
  if (is >> s; !s.empty()) v= read(s);
  return is;
 }
};

namespace bigint_internal {
// 16 進の 1 塊の桁数。16^15 = 2^60 なので、塊の値は u64 に収まる。
constexpr int HEX_BLOCK= 15;

// '0'..'9'、'A'..'F'、'a'..'f' の値を返す。
inline u32 hex_digit_value(char c) { return c <= '9' ? u32(c - '0') : u32((c | 32) - 'a' + 10); }

// (16^HEX_BLOCK)^{2^j} (j = 0 .. levels - 1) の表。2 乗で倍にする。
inline std::vector<BigInt> hex_powers(int levels) {
 std::vector<BigInt> pw(levels);
 if (!levels) return pw;
 pw[0]= BigInt(u64(1) << 60);
 for (int j= 1; j < levels; ++j) pw[j]= pw[j - 1] * pw[j - 1];
 return pw;
}

// b[l .. l + len) の値。len は 2 の冪 (level = log2(len)) で、b[j] は (16^15)^j の位の塊。
inline BigInt from_hex_rec(const std::vector<u64>& b, const std::vector<BigInt>& pw, int l, int len, int level) {
 if (level == 0) return BigInt(b[l]);
 const int half= len >> 1;
 const BigInt hi= from_hex_rec(b, pw, l + half, half, level - 1);
 const BigInt lo= from_hex_rec(b, pw, l, half, level - 1);
 return hi * pw[level - 1] + lo;
}

// x が持つ 16 進の塊を、上位から l 番目の塊から out に書く。len = 2^level 個の塊。
inline void to_hex_rec(const BigInt& x, const std::vector<BigInt>& pw, int l, int len, int level, std::string& out) {
 if (level == 0) {
  u64 v= 0;
  for (int i= int(x.d.size()); i--;) v= v * BASE + x.d[i];
  for (int i= HEX_BLOCK; i--; v>>= 4) out[std::size_t(l) * HEX_BLOCK + i]= "0123456789ABCDEF"[v & 15];
  return;
 }
 BigInt hi, lo;
 divmod(x, pw[level - 1], hi, lo);
 const int half= len >> 1;
 to_hex_rec(hi, pw, l, half, level - 1, out);
 to_hex_rec(lo, pw, l + half, half, level - 1, out);
}
}  // namespace bigint_internal

// 16 進の文字列から。符号 ('+' と '-' を複数でも) と "0x"/"0X" の接頭辞を受け、桁は大文字と小文字の
// どちらでもよい。先頭の 0 は無視し、全部 0 なら符号を付けない。
inline BigInt BigInt::from_hex(std::string_view s) {
 using namespace bigint_internal;
 int p= 0, e= int(s.size());
 bool negative= false;
 for (; p < e && (s[p] == '-' || s[p] == '+'); ++p)
  if (s[p] == '-') negative= !negative;
 if (e - p >= 2 && s[p] == '0' && (s[p + 1] == 'x' || s[p + 1] == 'X')) p+= 2;
 while (p < e && s[p] == '0') ++p;
 BigInt r;
 if (p < e) {
  const int chunks= (e - p + HEX_BLOCK - 1) / HEX_BLOCK;
  if (chunks == 1) {
   u64 x= 0;
   for (int q= p; q < e; ++q) x= (x << 4) | hex_digit_value(s[q]);
   r.d= BigInt(x).d;
  } else {
   int level= 0;
   while ((1 << level) < chunks) ++level;
   std::vector<u64> b(std::size_t(1) << level, 0);
   for (int j= 0; j < chunks; ++j) {
    const int hi= e - j * HEX_BLOCK, lo= std::max(p, hi - HEX_BLOCK);
    u64 x= 0;
    for (int q= lo; q < hi; ++q) x= (x << 4) | hex_digit_value(s[q]);
    b[j]= x;
   }
   const std::vector<BigInt> pw= hex_powers(level);
   r.d= from_hex_rec(b, pw, 0, 1 << level, level).d;
  }
  r.neg= negative;
 }
 return r;
}

// 16 進の文字列へ。負の数に '-' を付け、桁は大文字で、先頭に 0 を付けず、0 は "0" を返す。
inline std::string BigInt::to_hex() const {
 using namespace bigint_internal;
 if (d.empty()) return "0";
 if (d.size() <= 2) {
  u64 v= d[0] + (d.size() == 2 ? u64(d[1]) * BASE : 0);
  char buf[HEX_BLOCK + 1];
  int n= 0;
  do buf[n++]= "0123456789ABCDEF"[v & 15], v>>= 4; while (v);
  std::string s;
  if (neg) s.push_back('-');
  while (n) s.push_back(buf[--n]);
  return s;
 }
 // 10 進の桁数 dec から、16 進の桁数の上界 ceil(dec log16 10) を出し (3322/4000 > log16 10)、
 // 塊の数を 2 の冪に切り上げる。上を 0 で埋めた分は、書いたあとに先頭の 0 を落とす。
 long long dec= 9ll * (static_cast<long long>(d.size()) - 1);
 for (u32 t= d.back(); t; t/= 10) ++dec;
 const int hmax= int((dec * 3322 + 3999) / 4000);
 int level= 0;
 while ((1 << level) < (hmax + HEX_BLOCK - 1) / HEX_BLOCK) ++level;
 const std::vector<BigInt> pw= hex_powers(level);
 std::string out(std::size_t(1 << level) * HEX_BLOCK, '0');
 to_hex_rec(*this, pw, 0, 1 << level, level, out);
 std::string s= out.substr(out.find_first_not_of('0'));
 if (neg) s.insert(s.begin(), '-');
 return s;
}
