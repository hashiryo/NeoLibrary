#pragma once
// 2 進の多倍長整数。桁は u32 で 2^32 進法に持ち (下位の桁から並べる)、符号は別に持つ。
// 16 進の入出力は 16 進の 8 文字が 1 桁にそのまま入るので、桁数に比例する。型の文字の形は 16 進なので、
// 1 トークンを受ける read と out に書き足す write と、ostream と istream の演算子も 16 進で書く。
// 10 進の入出力は基数の変換が要るので、10^9 の塊に分け、塊の数が 2 の冪になるよう上を 0 で埋めて、
// (10^9)^{2^j} を掛けて足す分割統治 (from_decimal) と、同じ冪で割って上と下に分ける分割統治 (to_decimal) で
// O(M(n) log n) にする。(10^9)^{2^j} の表は変換の中で作り、使い回す。
// 積は 3 素数の NTT (crt.hpp の crt_engine<Ntt>::conv_at) と Garner で求める。係数の上界
// min(n, m) (2^32 - 1)^2 は 3 素数の積 (約 2^89.2) 未満でなければならないが、2^32 進法では
// min(n, m) が 2^25 桁 (16 進で 2^28 文字) まで覆うので、実際の大きさでは気にしなくてよい。
// 割り算は、除数か商が短いときは Knuth の D。長いときは除数の逆数の近似を倍々に詰めて作り、
// 商を P 桁ずつの塊に分けて求める。塊ごとの商は割られる数の上の桁だけを逆数に掛けて求め、余りを見て直す。
// 逆数の段の積も、上の桁への繰り上げに要る分だけを掛ける。
// P は掛け算の長さの見積もりで選ぶ (逆数は倍々の段の積を足して見る)。
// 塊ごとの 2 つの積は、逆数と除数の変換を 1 回だけ作って使い回す (核の forward と pointwise_mul と inverse)。
// 塊が 1 つだけのときは作り置きの分が浮かないので作らない。
// 丸めは C++ と同じ切り捨てで、余りの符号は割られる数に合わせる。
// シフトは 32 の倍数の桁の移動と、32 bit 未満のずらしで行う。負の数の >> は床 (算術シフト) にする。
// & と | と ^ は 0 以上の値どうしだけを受ける (負の数は assert で止める)。
// BigInt (10^9 進法) との直接の変換の口は置かない。10 進の文字列を通せば変換できる。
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
#include "neo/base/core/convolve/ntt.hpp"

namespace binary_bigint_internal {
using u32= unsigned;
using u64= unsigned long long;
using u128= unsigned __int128;
constexpr u64 BASE= u64(1) << 32;
// 16 進の 8 文字、10 進の 9 文字が 1 桁 (1 塊) に対応する。
constexpr int HEX_DIG= 8;
constexpr int DEC_DIG= 9;
constexpr u32 DEC_BASE= 1000000000;

// 積に使う 3 素数 (crt_internal::PRIMES の先頭 3 本と同じ)。
constexpr u32 Q0= 998244353, Q1= 897581057, Q2= 880803841;

constexpr u64 pow_mod(u64 a, u64 e, u64 p) {
 u64 r= 1;
 while (e) {
  if (e & 1) r= r * a % p;
  a= a * a % p, e>>= 1;
 }
 return r;
}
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
  r[i]= u32(t), c= t >> 32;
 }
 r[e]= u32(c);
 trim(r);
 return r;
}

// a >= b のとき、a - b を a に書く。
inline void sub_abs_inplace(std::vector<u32>& a, const std::vector<u32>& b) {
 assert(cmp_abs(a, b) >= 0);
 long long borrow= 0;
 for (size_t i= 0; i < b.size(); ++i) {
  const long long t= (long long)a[i] - (long long)b[i] - borrow;
  if (t < 0) a[i]= u32(t + (long long)BASE), borrow= 1;
  else a[i]= u32(t), borrow= 0;
 }
 for (size_t i= b.size(); i < a.size() && borrow; ++i) {
  if (a[i]) a[i]--, borrow= 0;
  else a[i]= u32(BASE - 1);
 }
 assert(!borrow);
 trim(a);
}

// a >= b のとき a - b を a に書く。a < b のときは空にする (逆数の詰めで、ずれても止まらないように)。
inline void sub_abs_inplace_or_zero(std::vector<u32>& a, const std::vector<u32>& b) {
 if (cmp_abs(a, b) < 0) a.clear();
 else sub_abs_inplace(a, b);
}

// a - b (a >= b のとき)。足りなければ空を返す。
inline std::vector<u32> sub_or_zero(const std::vector<u32>& a, const std::vector<u32>& b) {
 if (cmp_abs(a, b) < 0) return {};
 std::vector<u32> r= a;
 sub_abs_inplace(r, b);
 return r;
}

inline std::vector<u32> mul_small(const std::vector<u32>& a, u32 m) {
 if (a.empty() || m == 0) return {};
 std::vector<u32> r(a.size() + 1);
 u64 c= 0;
 for (size_t i= 0; i < a.size(); ++i) {
  const u64 t= u64(a[i]) * m + c;
  r[i]= u32(t), c= t >> 32;
 }
 r[a.size()]= u32(c);
 trim(r);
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
  ua[i]= u32(t), c= t >> 32;
 }
 ua[n]= u32(c);
 c= 0;
 for (int i= 0; i < m; ++i) {
  const u64 t= u64(b[i]) * d + c;
  ub[i]= u32(t), c= t >> 32;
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
   carry= t >> 32;
   const u64 lo= u64(u32(t)) + borrow;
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
    ua[j + i]= u32(t), cc= t >> 32;
   }
   ua[j + m]= u32(u64(ua[j + m]) + cc);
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

// b は正規化済み (m 桁、末尾は BASE/2 以上)。BASE^(m+P) / b の近似 (P + 1 桁) を返す。誤差は数 ulp。
// p 桁の近似から 2p 桁の近似を作るには、除数の上の 2p + 2 桁で足りる。そこで p を倍にしながら P + 2 桁まで詰め、
// p が m/2 より小さい間は短い除数で掛ける (掛け算の大きさが p に比例し、和が最後の段の 2 倍に収まる)。
// E との積は、繰り上げを作る 2 桁を残して E の下の桁を切り落とす (E の下の桁は積の下の桁にしか効かない)。
// 倍々の誤差は切り捨てに引かれて 1 ulp より大きくなることがあるので、最後に答えの桁で 1 回詰める。
inline std::vector<u32> reciprocal(const u32* b, int m, int P) {
 std::vector<u32> dividend(m + 2, 0), x, rr;
 dividend[m + 1]= 1;  // BASE^(m+1)
 knuth_divmod(dividend.data(), m + 2, b, m, x, rr);  // x = floor(BASE^(m+1) / b) (2 桁)
 int p= 1;
 while (p < P + 2) {
  const int h= std::min(m, 2 * p + 2);  // b の上の h 桁で足りる
  std::vector<u32> E(h + p + 1, 0);
  E[h + p]= 1;
  sub_abs_inplace_or_zero(E, mul(std::vector<u32>(b + (m - h), b + m), x));  // E = BASE^(h+p) - b_hi x
  // E の下 (h - 2 - p) 桁は積の下 h 桁にしか効かないので、上の桁だけを x に掛ける。
  // 積の h - 2 桁目と h - 1 桁目から h 桁目への繰り上げを作る (下の桁の寄与は 1 未満)。
  const int st= std::max(0, h - 2 - p);
  const std::vector<u32> y= mul(std::vector<u32>(E.begin() + std::min(st, int(E.size())), E.end()), x);
  auto yat= [&](int j) { return 0 <= j && j < int(y.size()) ? y[j] : 0u; };
  u128 carry= (u128(yat(h - 1 - st)) * BASE + yat(h - 2 - st)) >> 64;
  std::vector<u32> T(2 * p + 2);
  for (int i= 0; i < 2 * p + 2; ++i) {
   const u128 t= yat(h + i - st) + carry;
   T[i]= u32(t), carry= t >> 32;
  }
  assert(carry == 0);
  trim(T);  // floor(E x / BASE^h)
  x.insert(x.begin(), p, 0);
  x= add_abs(x, T);
  p*= 2;
 }
 // 答えの桁にそろえてから 1 回詰める (E = BASE^(m+P) - b I、I += floor(E I / BASE^(m+P)))。
 std::vector<u32> I= x;
 if (P > p) I.insert(I.begin(), P - p, 0);
 else if (P < p) I.erase(I.begin(), I.begin() + (p - P)), trim(I);
 std::vector<u32> target(m + P + 1, 0);
 target[m + P]= 1;
 const std::vector<u32> prod= mul(std::vector<u32>(b, b + m), I);
 const bool above= cmp_abs(target, prod) < 0;  // I が真の逆数より大きい
 const std::vector<u32> E= above ? sub_or_zero(prod, target) : sub_or_zero(target, prod);
 // W = E x I も、E の下 (m - 2) 桁は W の下 (m + P) 桁にしか効かないので、上の桁だけを掛ける。
 const int st= std::min(m - 2, int(E.size()));
 const std::vector<u32> y= mul(std::vector<u32>(E.begin() + st, E.end()), I);
 auto yat= [&](int j) { return 0 <= j && j < int(y.size()) ? y[j] : 0u; };
 u128 carry= (u128(yat(P + 1)) * BASE + yat(P)) >> 64;
 std::vector<u32> W(P + 2);
 for (int i= 0; i < P + 2; ++i) {
  const u128 t= yat(P + 2 + i) + carry;
  W[i]= u32(t), carry= t >> 32;
 }
 assert(carry == 0);
 trim(W);
 I= above ? sub_or_zero(I, W) : add_abs(I, W);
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
   r[i]= u32(t), carry= t >> 32;
  }
  assert(carry == 0);
  trim(r);
  return r;
 }
 const int sz= n + m - 1;
 std::vector<u32> xa(n), xb(m), rs(std::size_t(3) * sz);
 auto conv= [&]<u32 P>(u32* out) {
  for (int i= 0; i < n; ++i) xa[i]= a[i] % P;
  for (int i= 0; i < m; ++i) xb[i]= b[i] % P;
  crt_engine<Ntt>::template conv_at<P>(xa.data(), n, xb.data(), m, sz, out);
 };
 conv.template operator()<Q0>(rs.data());
 conv.template operator()<Q1>(rs.data() + sz);
 conv.template operator()<Q2>(rs.data() + 2 * sz);
 std::vector<u32> r(n + m);
 u128 carry= 0;
 for (int i= 0; i < sz; ++i) {
  const u128 t= garner3(rs[i], rs[sz + i], rs[2 * sz + i]) + carry;
  r[i]= u32(t), carry= t >> 32;
 }
 for (int i= sz; carry; ++i) r[i]= u32(carry), carry>>= 32;
 trim(r);
 return r;
}

// 素数 P の下で、片方 (b) の変換を作り置きして、いくつもの a との積を求める。
// 割り算の塊ごとの積のように、同じ b を何度も掛ける所で変換の作り直しを省く。
// 積の長さは、作るときに決めた l (nmax + m - 1 以上の 2 冪) で一定にする。
template <unsigned P> struct cached_mul {
 using Z= ZMod<P>;
 ntt_internal::NttTransform<Z> tb;  // b の変換
 int blen= 0, len= 0;
 // b (m 桁) の変換を、a が nmax 桁まで来る長さで作る。法がその長さの変換を持たなければ false。
 bool build(const u32* b, int m, int nmax, std::vector<u32>& wa) {
  int l= 1;
  while (l < nmax + m - 1) l<<= 1;
  if (l < 128) l= 128;
  if ((P - 1) % unsigned(l)) return false;
  blen= m, len= l;
  if (int(wa.size()) < l) wa.resize(l);
  for (int i= 0; i < m; ++i) wa[i]= b[i] % P;
  Ntt::forward(reinterpret_cast<const Z*>(wa.data()), m, l, tb);
  return true;
 }
 // a (n 桁) との積にこの変換を使うと得か。mul が素朴な積に落ちず、同じ長さの変換を使うときだけ。
 bool worth(int n) const {
  if (std::min(n, blen) <= 64) return false;
  int l= 1;
  while (l < n + blen - 1) l<<= 1;
  return l == len;
 }
 // a (n 桁) との積の係数 (素数 P の下での値) を res[0..n+blen-1) に書く。
 // wa は長さ n 以上の作業場所で、scratch と out は呼ぶ側が素数どうしで使い回してよい。
 void apply(const u32* a, int n, std::vector<u32>& wa, ntt_internal::NttTransform<Z>& scratch, std::vector<Z>& out, u32* res) const {
  if (int(wa.size()) < n) wa.resize(n);
  for (int i= 0; i < n; ++i) wa[i]= a[i] % P;
  Ntt::forward(reinterpret_cast<const Z*>(wa.data()), n, len, scratch);
  Ntt::pointwise_mul(scratch, scratch, tb);
  if (int(out.size()) < len) out.resize(len);
  Ntt::inverse(scratch, out.data());
  const int top= n + blen - 1;
  for (int k= 0; k < top; ++k) res[k]= out[k].val();
 }
};

// a / b の商と余り (どちらも非負)。a >= b >= 1 で、b の末尾は 0 でない。
// 除数が短いか商が短いときは Knuth の D。それ以外は正規化したうえで逆数の近似を作り、
// 商を P 桁ずつの塊に分けて求める。塊ごとの商は cur x I の上 P 桁で、余りを見て直す。
inline void divmod_pos(const std::vector<u32>& a, const std::vector<u32>& b, std::vector<u32>& q, std::vector<u32>& r) {
 const int n0= int(a.size()), m0= int(b.size());
 if (m0 <= 512 || n0 - m0 + 1 <= 24) {
  knuth_divmod(a.data(), n0, b.data(), m0, q, r);
  return;
 }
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
 // 商を P 桁ずつの塊に分ける。塊の数は、掛け算の長さの見積もりで選ぶ。
 // 手間の単位は、長さ l (2 の冪) の積 1 回の主な項 l log l に合わせる。積 1 回は l log l + 30000。
 // 逆数は倍々の段 (b の上の桁 x と E x の 2 回) と最後の詰め (b x I と E x I) の積を足し、
 // p が小さい段は素朴な積に落ちる分を 0.7 倍で見る。
 // 塊ごとの I の積は cur の上の桁だけを掛けるので 2P + 3 桁、B の積は m + P + 1 桁で足りる。
 const auto len_cost= [](u64 sz) {
  u64 l= 1;
  int lg= 0;
  while (l < sz) l<<= 1, ++lg;
  return l * u64(lg);
 };
 const auto mul_cost= [&](u64 sz) { return len_cost(sz) + 30000; };
 const auto recip_cost= [&](u64 mm, u64 P) {
  u64 c= 0;
  for (u64 p= 1; p < P + 2; p*= 2) {
   const u64 h= std::min<u64>(mm, 2 * p + 2);
   c+= mul_cost(h + p) + mul_cost(h + 2 * p + 1);
  }
  c+= mul_cost(mm + P + 1) + mul_cost(mm + 2 * P + 2);
  return c * 7 / 10;
 };
 u64 nb= 1, best= ~u64(0);
 for (u64 t= 1; t <= 24 && u64(K) >= 24 * t; ++t) {
  const u64 P= (u64(K) + t - 1) / t;
  // 塊ごとの 2 つの積は、I と B の変換を作り置きすると 1 回あたり 3/4 になる。作り置きが 1/4 かかる。
  const u64 blk= mul_cost(2 * P + 3) + mul_cost(u64(m) + P + 1);
  const u64 c= recip_cost(u64(m), P) + (3 * t + 1) * blk / 4;
  if (c < best) best= c, nb= t;
 }
 const int P= int((u64(K) + nb - 1) / nb);
 const std::vector<u32> I= reciprocal(B.data(), m, P);  // BASE^(m+P) / B の近似 (P + 1 桁)
 q.assign(K, 0);
 const std::vector<u32> one(1, 1);
 std::vector<u32> rem;  // 直前までの余り (< B)
 // 塊ごとの 2 つの積 (cur x I と qi x B) で、I と B の変換を 1 回だけ作って使い回す。
 // 塊が 1 つだけなら作り置きの分が浮かないので作らない。
 bool cache_on= nb >= 2;
 std::vector<u32> wa;
 cached_mul<Q0> ci0, cb0;
 cached_mul<Q1> ci1, cb1;
 cached_mul<Q2> ci2, cb2;
 ntt_internal::NttTransform<ZMod<Q0>> sc0;
 ntt_internal::NttTransform<ZMod<Q1>> sc1;
 ntt_internal::NttTransform<ZMod<Q2>> sc2;
 std::vector<ZMod<Q0>> ou0;
 std::vector<ZMod<Q1>> ou1;
 std::vector<ZMod<Q2>> ou2;
 if (cache_on) {
  cache_on= ci0.build(I.data(), int(I.size()), P + 2, wa) && ci1.build(I.data(), int(I.size()), P + 2, wa) && ci2.build(I.data(), int(I.size()), P + 2, wa);
  cache_on= cache_on && cb0.build(B.data(), m, P + 1, wa) && cb1.build(B.data(), m, P + 1, wa) && cb2.build(B.data(), m, P + 1, wa);
 }
 std::vector<u32> rs, rs2;  // 3 素数分の係数 (積ごとに [0, top) を 3 本)
 int hi= n, left= K, pos= K;
 for (bool first= true; left > 0; first= false) {
  const int s= std::min(P, left);
  std::vector<u32> cur;
  if (first) {
   // 最初の塊は A の上の (m + s - 1) 桁。B が m 桁なので cur < B BASE^s になり、商が s 桁に収まる。
   const int lo= n - (m + s - 1);
   cur.assign(A.begin() + lo, A.end()), hi= lo;
  } else {
   // rem を s 桁上げて、A の続きの s 桁を足す。rem < B なので cur < B BASE^s。
   cur= rem;
   cur.insert(cur.begin(), s, 0);
   cur= add_abs(cur, std::vector<u32>(A.begin() + (hi - s), A.begin() + hi));
   hi-= s;
  }
  // cur / B の商 (s 桁) を cur x I の上で求め、余りを見て直す。
  // cur の下 (m - 2) 桁は積の下 (off - 1) 桁にしか効かないので、上の桁 (m - 2 桁目から) だけを I に掛ける。
  const int st= std::min(m - 2, int(cur.size()));
  const int ncur= int(cur.size()) - st;
  std::vector<u32> qi(s + 1);
  if (cache_on && ci0.worth(ncur)) {
   // 積の係数 [0, ncur + len(I) - 1) を 3 素数で求め、桁の繰り上げを回して y[P+2 .. P+s+2] を取る。
   const int top= ncur + int(I.size()) - 1;
   rs.resize(std::size_t(3) * top);
   ci0.apply(cur.data() + st, ncur, wa, sc0, ou0, rs.data());
   ci1.apply(cur.data() + st, ncur, wa, sc1, ou1, rs.data() + top);
   ci2.apply(cur.data() + st, ncur, wa, sc2, ou2, rs.data() + 2 * top);
   u128 carry= 0;
   for (int k= 0; k < P + s + 3; ++k) {
    const u128 t= k < top ? garner3(rs[k], rs[top + k], rs[2 * top + k]) + carry : carry;
    carry= t >> 32;
    if (k >= P + 2) qi[k - P - 2]= u32(t);
   }
  } else {
   // mul の y はすでに桁に直した値なので、そのまま商の桁になる。
   const std::vector<u32> y= mul(std::vector<u32>(cur.begin() + st, cur.end()), I);
   for (int i= 0; i < s + 1; ++i) {
    const int j= P + 2 + i;
    qi[i]= j < int(y.size()) ? y[j] : 0u;
   }
  }
  trim(qi);
  std::vector<u32> qb;
  const int nqi= int(qi.size());
  if (cache_on && cb0.worth(nqi)) {
   const int ql= nqi + m;  // 積の桁数 (繰り上げの分を 1 桁足す)
   const int top= ql - 1;  // 積の係数の数
   rs2.resize(std::size_t(3) * top);
   cb0.apply(qi.data(), nqi, wa, sc0, ou0, rs2.data());
   cb1.apply(qi.data(), nqi, wa, sc1, ou1, rs2.data() + top);
   cb2.apply(qi.data(), nqi, wa, sc2, ou2, rs2.data() + 2 * top);
   qb.assign(ql, 0);
   u128 c= 0;
   for (int k= 0; k < ql; ++k) {
    const u128 t= k < top ? garner3(rs2[k], rs2[top + k], rs2[2 * top + k]) + c : c;
    qb[k]= u32(t), c= t >> 32;
   }
   assert(c == 0);
   trim(qb);
  } else {
   qb= mul(qi, B);
  }
  while (cmp_abs(cur, qb) < 0) sub_abs_inplace(qi, one), sub_abs_inplace(qb, B);
  rem= cur;
  sub_abs_inplace(rem, qb);
  while (cmp_abs(rem, B) >= 0) qi= add_abs(qi, one), sub_abs_inplace(rem, B);
  pos-= s;
  for (int i= 0; i < s; ++i) q[pos + i]= i < int(qi.size()) ? qi[i] : 0;
  left-= s;
 }
 trim(q);
 // 余りは d 倍されているので、d で割って戻す。
 u32 z;
 r= divmod_small(rem, d, z);
 assert(z == 0);
}

// 十進の文字列の '0'..'9' を値にする。
inline u32 dec_digit_value(char c) { return u32(c - '0'); }
// '0'..'9'、'A'..'F'、'a'..'f' の値を返す。
inline u32 hex_digit_value(char c) { return c <= '9' ? u32(c - '0') : u32((c | 32) - 'a' + 10); }
}  // namespace binary_bigint_internal

// 2 進の多倍長整数。符号と 2^32 進の桁 (下位から、末尾に 0 を置かない) を持つ。0 の符号は正。
// 除算は C++ と同じ切り捨てで、余りの符号は割られる数に合わせる。
struct BinaryBigInt {
 using u32= binary_bigint_internal::u32;
 bool neg= false;
 std::vector<u32> d;

 BinaryBigInt()= default;
 template <class T> requires std::is_integral_v<T> BinaryBigInt(T v) {
  unsigned long long x;
  if constexpr (std::is_signed_v<T>) {
   if (v < 0) neg= true, x= 0ull - (unsigned long long)v;
   else x= (unsigned long long)v;
  } else {
   x= (unsigned long long)v;
  }
  if (x) {
   d.assign(1, u32(x));
   if (x >> 32) d.push_back(u32(x >> 32));
  }
 }
 // 10 進の文字列から。符号 ('+' と '-' を複数でも) を受け、先頭の 0 は無視する。
 static BinaryBigInt from_decimal(std::string_view s);
 std::string to_decimal() const;
 // 16 進の文字列から。符号 ('+' と '-' を複数でも) と "0x"/"0X" の接頭辞を受け、桁は大文字と小文字の
 // どちらでもよい。先頭の 0 は無視し、全部 0 なら符号を付けない。
 static BinaryBigInt from_hex(std::string_view s);
 std::string to_hex() const;
 // 型の文字の形は 16 進なので、read と write と stream の演算子は 16 進で読み書きする。
 static BinaryBigInt read(std::string_view s) { return from_hex(s); }
 void write(std::string& out) const;
 bool is_zero() const { return d.empty(); }
 void normalize() {
  binary_bigint_internal::trim(d);
  if (d.empty()) neg= false;
 }
 BinaryBigInt abs() const {
  BinaryBigInt r= *this;
  r.neg= false;
  return r;
 }
 BinaryBigInt operator-() const {
  BinaryBigInt r= *this;
  if (!r.d.empty()) r.neg= !r.neg;
  return r;
 }
 friend int cmp(const BinaryBigInt& a, const BinaryBigInt& b) {
  if (a.neg != b.neg) return a.neg ? -1 : 1;
  const int c= binary_bigint_internal::cmp_abs(a.d, b.d);
  return a.neg ? -c : c;
 }
 friend bool operator==(const BinaryBigInt& a, const BinaryBigInt& b) { return a.neg == b.neg && a.d == b.d; }
 friend bool operator!=(const BinaryBigInt& a, const BinaryBigInt& b) { return !(a == b); }
 friend bool operator<(const BinaryBigInt& a, const BinaryBigInt& b) { return cmp(a, b) < 0; }
 friend bool operator>(const BinaryBigInt& a, const BinaryBigInt& b) { return cmp(a, b) > 0; }
 friend bool operator<=(const BinaryBigInt& a, const BinaryBigInt& b) { return cmp(a, b) <= 0; }
 friend bool operator>=(const BinaryBigInt& a, const BinaryBigInt& b) { return cmp(a, b) >= 0; }
 friend BinaryBigInt operator+(const BinaryBigInt& a, const BinaryBigInt& b) {
  using namespace binary_bigint_internal;
  BinaryBigInt r;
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
 friend BinaryBigInt operator-(const BinaryBigInt& a, const BinaryBigInt& b) { return a + (-b); }
 friend BinaryBigInt operator*(const BinaryBigInt& a, const BinaryBigInt& b) {
  BinaryBigInt r;
  r.d= binary_bigint_internal::mul(a.d, b.d);
  r.neg= !r.d.empty() && (a.neg != b.neg);
  return r;
 }
 // 商と余り (切り捨て)。b は 0 でないこと。
 friend void divmod(const BinaryBigInt& a, const BinaryBigInt& b, BinaryBigInt& q, BinaryBigInt& r) {
  using namespace binary_bigint_internal;
  assert(!b.d.empty());
  if (a.d.empty()) {
   q= BinaryBigInt(), r= BinaryBigInt();
   return;
  }
  if (cmp_abs(a.d, b.d) < 0) {
   q= BinaryBigInt(), r= a;
   return;
  }
  divmod_pos(a.d, b.d, q.d, r.d);
  q.neg= !q.d.empty() && (a.neg != b.neg), r.neg= !r.d.empty() && a.neg;
 }
 friend BinaryBigInt operator/(const BinaryBigInt& a, const BinaryBigInt& b) {
  BinaryBigInt q, r;
  divmod(a, b, q, r);
  return q;
 }
 friend BinaryBigInt operator%(const BinaryBigInt& a, const BinaryBigInt& b) {
  BinaryBigInt q, r;
  divmod(a, b, q, r);
  return r;
 }
 // 2^s 倍。s >= 0。
 friend BinaryBigInt operator<<(const BinaryBigInt& a, int s) {
  using namespace binary_bigint_internal;
  assert(s >= 0);
  BinaryBigInt r;
  if (a.d.empty()) return r;
  const int ws= s >> 5, bs= s & 31;
  r.d.assign(a.d.size() + ws + (bs ? 1 : 0), 0);
  if (bs == 0) {
   for (size_t i= 0; i < a.d.size(); ++i) r.d[i + ws]= a.d[i];
  } else {
   u32 carry= 0;
   for (size_t i= 0; i < a.d.size(); ++i) {
    r.d[i + ws]= u32(u64(a.d[i]) << bs) | carry;
    carry= u32(u64(a.d[i]) >> (32 - bs));
   }
   r.d[a.d.size() + ws]= carry;
  }
  trim(r.d), r.neg= a.neg;
  return r;
 }
 // floor(a / 2^s)。s >= 0。負の数は床 (算術シフト) なので -1 >> 1 は -1 になり、切り捨ての / とは違う。
 friend BinaryBigInt operator>>(const BinaryBigInt& a, int s) {
  using namespace binary_bigint_internal;
  assert(s >= 0);
  BinaryBigInt r;
  if (a.d.empty()) return r;
  const int ws= s >> 5, bs= s & 31;
  // 落としたビットがあるか (負の数を床に丸めるのに使う)。
  bool lost= false;
  for (int i= 0; i < ws && i < int(a.d.size()) && !lost; ++i) lost= a.d[i] != 0;
  if (a.neg && !lost && bs && ws < int(a.d.size())) lost= (a.d[ws] & ((u32(1) << bs) - 1)) != 0;
  if (ws >= int(a.d.size())) {
   // 絶対値の桁が全部落ちる。a は 0 でないので落としたビットがあり、負なら -1 (床) になる。
   if (a.neg) r.d.assign(1, 1), r.neg= true;
   return r;
  }
  const int n= int(a.d.size()) - ws;
  r.d.assign(n, 0);
  if (bs == 0) {
   for (int i= 0; i < n; ++i) r.d[i]= a.d[i + ws];
  } else {
   for (int i= 0; i < n; ++i) {
    const u32 hi= i + 1 < n ? a.d[i + ws + 1] : 0;
    r.d[i]= (a.d[i + ws] >> bs) | u32(u64(hi) << (32 - bs));
   }
  }
  trim(r.d);
  if (a.neg) {
   if (lost) {
    // 絶対値に 1 を足してから符号を付ける (床)。
    u64 c= 1;
    for (size_t i= 0; i < r.d.size() && c; ++i) {
     const u64 t= u64(r.d[i]) + c;
     r.d[i]= u32(t), c= t >> 32;
    }
    if (c) r.d.push_back(u32(c));
   }
   r.neg= true;
  }
  return r;
 }
 // 0 以上の値どうしのビットごとの演算。負の数は assert で止める。
 friend BinaryBigInt operator&(const BinaryBigInt& a, const BinaryBigInt& b) {
  using namespace binary_bigint_internal;
  assert(!a.neg && !b.neg);
  BinaryBigInt r;
  const size_t n= std::min(a.d.size(), b.d.size());
  r.d.resize(n);
  for (size_t i= 0; i < n; ++i) r.d[i]= a.d[i] & b.d[i];
  trim(r.d);
  return r;
 }
 friend BinaryBigInt operator|(const BinaryBigInt& a, const BinaryBigInt& b) {
  using namespace binary_bigint_internal;
  assert(!a.neg && !b.neg);
  BinaryBigInt r;
  const size_t n= std::max(a.d.size(), b.d.size());
  r.d.resize(n);
  for (size_t i= 0; i < n; ++i) r.d[i]= (i < a.d.size() ? a.d[i] : 0) | (i < b.d.size() ? b.d[i] : 0);
  trim(r.d);
  return r;
 }
 friend BinaryBigInt operator^(const BinaryBigInt& a, const BinaryBigInt& b) {
  using namespace binary_bigint_internal;
  assert(!a.neg && !b.neg);
  BinaryBigInt r;
  const size_t n= std::max(a.d.size(), b.d.size());
  r.d.resize(n);
  for (size_t i= 0; i < n; ++i) r.d[i]= (i < a.d.size() ? a.d[i] : 0) ^ (i < b.d.size() ? b.d[i] : 0);
  trim(r.d);
  return r;
 }
 BinaryBigInt& operator+=(const BinaryBigInt& b) { return *this= *this + b; }
 BinaryBigInt& operator-=(const BinaryBigInt& b) { return *this= *this - b; }
 BinaryBigInt& operator*=(const BinaryBigInt& b) { return *this= *this * b; }
 BinaryBigInt& operator/=(const BinaryBigInt& b) { return *this= *this / b; }
 BinaryBigInt& operator%=(const BinaryBigInt& b) { return *this= *this % b; }
 BinaryBigInt& operator<<=(int s) { return *this= *this << s; }
 BinaryBigInt& operator>>=(int s) { return *this= *this >> s; }
 friend std::ostream& operator<<(std::ostream& os, const BinaryBigInt& v) {
  std::string s;
  v.write(s);
  return os << s;
 }
 friend std::istream& operator>>(std::istream& is, BinaryBigInt& v) {
  std::string s;
  if (is >> s; !s.empty()) v= read(s);
  return is;
 }
};

namespace binary_bigint_internal {
// (10^9)^{2^j} (j = 0 .. levels - 1) の表。2 乗で倍にする。
inline std::vector<BinaryBigInt> dec_powers(int levels) {
 std::vector<BinaryBigInt> pw(levels);
 if (!levels) return pw;
 pw[0]= BinaryBigInt(DEC_BASE);
 for (int j= 1; j < levels; ++j) pw[j]= pw[j - 1] * pw[j - 1];
 return pw;
}

// b[l .. l + len) の値。len は 2 の冪 (level = log2(len)) で、b[j] は (10^9)^j の位の塊。
inline BinaryBigInt from_dec_rec(const std::vector<u32>& b, const std::vector<BinaryBigInt>& pw, int l, int len, int level) {
 if (level == 0) return BinaryBigInt(b[l]);
 const int half= len >> 1;
 const BinaryBigInt hi= from_dec_rec(b, pw, l + half, half, level - 1);
 const BinaryBigInt lo= from_dec_rec(b, pw, l, half, level - 1);
 return hi * pw[level - 1] + lo;
}

// x が持つ 10 進の塊を、下位から l 番目の塊から out に書く。len = 2^level 個の塊。
inline void to_dec_rec(const BinaryBigInt& x, const std::vector<BinaryBigInt>& pw, int l, int len, int level, std::string& out) {
 if (level == 0) {
  u32 v= x.d.empty() ? 0 : x.d[0];  // x < 10^9 なので 1 桁に収まる
  for (int i= DEC_DIG; i--; v/= 10) out[std::size_t(l) * DEC_DIG + i]= char('0' + v % 10);
  return;
 }
 BinaryBigInt hi, lo;
 divmod(x, pw[level - 1], hi, lo);
 const int half= len >> 1;
 to_dec_rec(hi, pw, l, half, level - 1, out);
 to_dec_rec(lo, pw, l + half, half, level - 1, out);
}
}  // namespace binary_bigint_internal

// 10 進の文字列から。符号 ('+' と '-' を複数でも) を受け、先頭の 0 は無視する。
inline BinaryBigInt BinaryBigInt::from_decimal(std::string_view s) {
 using namespace binary_bigint_internal;
 int p= 0, e= int(s.size());
 bool negative= false;
 for (; p < e && (s[p] == '-' || s[p] == '+'); ++p)
  if (s[p] == '-') negative= !negative;
 while (p < e && s[p] == '0') ++p;
 BinaryBigInt r;
 if (p < e) {
  const int chunks= (e - p + DEC_DIG - 1) / DEC_DIG;
  if (chunks == 1) {
   u32 x= 0;
   for (int q= p; q < e; ++q) x= x * 10 + dec_digit_value(s[q]);
   if (x) r.d.assign(1, x);
  } else {
   int level= 0;
   while ((1 << level) < chunks) ++level;
   std::vector<u32> b(std::size_t(1) << level, 0);
   for (int j= 0; j < chunks; ++j) {
    const int hi= e - j * DEC_DIG, lo= std::max(p, hi - DEC_DIG);
    u32 x= 0;
    for (int q= lo; q < hi; ++q) x= x * 10 + dec_digit_value(s[q]);
    b[j]= x;
   }
   const std::vector<BinaryBigInt> pw= dec_powers(level);
   r.d= from_dec_rec(b, pw, 0, 1 << level, level).d;
  }
  r.neg= negative;
 }
 return r;
}

// 10 進の文字列へ。負の数に '-' を付け、先頭に 0 を付けず、0 は "0" を返す。
inline std::string BinaryBigInt::to_decimal() const {
 using namespace binary_bigint_internal;
 if (d.empty()) return "0";
 // 2 進の桁数から、10 進の桁数の上界 ceil(bits log10 2) を出し (30103/100000 > log10 2)、
 // 塊の数を 2 の冪に切り上げる。上を 0 で埋めた分は、書いたあとに先頭の 0 を落とす。
 long long bits= 32ll * (static_cast<long long>(d.size()) - 1);
 for (u32 t= d.back(); t; t>>= 1) ++bits;
 const long long dec= (bits * 30103 + 99999) / 100000;
 int level= 0;
 while ((1 << level) < (dec + DEC_DIG - 1) / DEC_DIG) ++level;
 const std::vector<BinaryBigInt> pw= dec_powers(level);
 std::string out(std::size_t(1 << level) * DEC_DIG, '0');
 to_dec_rec(*this, pw, 0, 1 << level, level, out);
 std::string s= out.substr(out.find_first_not_of('0'));
 if (neg) s.insert(s.begin(), '-');
 return s;
}

// 16 進の文字列から。符号 ('+' と '-' を複数でも) と "0x"/"0X" の接頭辞を受け、桁は大文字と小文字の
// どちらでもよい。先頭の 0 は無視し、全部 0 なら符号を付けない。
inline BinaryBigInt BinaryBigInt::from_hex(std::string_view s) {
 using namespace binary_bigint_internal;
 int p= 0, e= int(s.size());
 bool negative= false;
 for (; p < e && (s[p] == '-' || s[p] == '+'); ++p)
  if (s[p] == '-') negative= !negative;
 if (e - p >= 2 && s[p] == '0' && (s[p + 1] == 'x' || s[p + 1] == 'X')) p+= 2;
 while (p < e && s[p] == '0') ++p;
 BinaryBigInt r;
 if (p < e) {
  const int nd= (e - p + HEX_DIG - 1) / HEX_DIG;
  r.d.resize(nd);
  for (int j= 0; j < nd; ++j) {
   const int hi= e - j * HEX_DIG, lo= std::max(p, hi - HEX_DIG);
   u32 x= 0;
   for (int q= lo; q < hi; ++q) x= (x << 4) | hex_digit_value(s[q]);
   r.d[j]= x;
  }
  trim(r.d);
  r.neg= negative && !r.d.empty();
 }
 return r;
}

// 16 進の文字列へ。負の数に '-' を付け、桁は大文字で、先頭に 0 を付けず、0 は "0" を返す。
inline std::string BinaryBigInt::to_hex() const {
 using namespace binary_bigint_internal;
 if (d.empty()) return "0";
 int top= 0;
 for (u32 t= d.back(); t; t>>= 4) ++top;
 std::string s;
 s.reserve((neg ? 1 : 0) + (d.size() - 1) * HEX_DIG + top);
 if (neg) s.push_back('-');
 {
  char buf[HEX_DIG];
  u32 v= d.back();
  for (int i= top; i--; v>>= 4) buf[i]= "0123456789ABCDEF"[v & 15];
  s.append(buf, top);
 }
 for (size_t i= d.size() - 1; i--;) {
  char buf[HEX_DIG];
  u32 v= d[i];
  for (int j= HEX_DIG; j--; v>>= 4) buf[j]= "0123456789ABCDEF"[v & 15];
  s.append(buf, HEX_DIG);
 }
 return s;
}

// 16 進で out の後ろに書き足す。to_hex と同じ形。
inline void BinaryBigInt::write(std::string& out) const {
 using namespace binary_bigint_internal;
 if (d.empty()) {
  out.push_back('0');
  return;
 }
 int top= 0;
 for (u32 t= d.back(); t; t>>= 4) ++top;
 if (neg) out.push_back('-');
 {
  char buf[HEX_DIG];
  u32 v= d.back();
  for (int i= top; i--; v>>= 4) buf[i]= "0123456789ABCDEF"[v & 15];
  out.append(buf, top);
 }
 for (size_t i= d.size() - 1; i--;) {
  char buf[HEX_DIG];
  u32 v= d[i];
  for (int j= HEX_DIG; j--; v>>= 4) buf[j]= "0123456789ABCDEF"[v & 15];
  out.append(buf, HEX_DIG);
 }
}
