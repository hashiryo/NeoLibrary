#pragma once
// 多倍長整数の本体 BasicBigInt<BASE>。BigInt (10^9 進) と BinaryBigInt (2^32 進) は、この型の別名 (BigInt.hpp、BinaryBigInt.hpp)。
// 桁は u32 で下位から並べ、符号は別に持つ。絶対値の計算は bigint_internal::Mag<BASE> にまとめてある。
// 積は、短い側が短いうちは素朴な積、長くなると 3 素数の NTT (crt.hpp の Crt)。
// 係数の上界 min(n, m) (BASE - 1)^2 は、3 素数の積 (約 2^89.3) 未満でなければならない。
// 2^32 進では短い側が 2^25 桁まで覆うので、先に変換の長さの上限 (2^23) が効く。
// 割り算は、除数か商が短いうちは Knuth の D、長くなると除数の逆数の近似を使い、商を P 桁ずつの塊に分けて上から決める。
// 近似も塊の商も必ず真の値を下から押さえるので、余りは負にならず、直すのは商を数回足すだけで済む。
// 余りも逆数の誤差も小さいと分かっているので、長さ L の巡回の積 (BASE^L - 1 を法とする積) で求め、変換の長さを積の桁数より短くする。
// 文字列は 10 進と 16 進。基数が合うほうは桁数に比例する。合わないほうは、塊に分けて分割統治で基数を変える。
// 先に ntt_scalar.hpp を読むと Crt が CrtEngine<NttScalar> になるので、スカラーの核で回る (Codeforces の 64 KiB 用)。
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstring>
#include <istream>
#include <optional>
#include <ostream>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/convolve/crt.hpp"
#include "neo/base/core/util/trim.hpp"

namespace bigint_internal {
using u32= unsigned;
using u64= unsigned long long;
using i128= __int128;
using u128= unsigned __int128;
using Vec= std::vector<u32>;
using crt_internal::Row;
using trim_internal::trim;

// 10 進の 8 桁と文字を、まとめて変換する。隣り合う桁を 2 つ、4 つ、8 つと合わせていく (書く方はその逆)。little endian でなければ 1 桁ずつ。
constexpr bool LITTLE= std::endian::native == std::endian::little;
inline u32 read8(const char* p) {
 u64 x= 0;
 if constexpr (LITTLE) {
  std::memcpy(&x, p, 8), x-= 0x3030303030303030ull, x= x * 10 + (x >> 8);
  return u32(((x & 0x000000FF000000FFull) * (100 + (1000000ull << 32)) + ((x >> 16) & 0x000000FF000000FFull) * (1 + (10000ull << 32))) >> 32);
 }
 for (int i= 0; i < 8; ++i) x= x * 10 + u64(p[i] - '0');
 return u32(x);
}
inline void write8(char* p, u32 v) {
 if constexpr (LITTLE) {
  u64 x= v / 10000 | u64(v % 10000) << 32, t= (x * 10486 >> 20) & 0x0000007F0000007Full;  // 4 桁ずつを 100 で割る
  x= t | (x - t * 100) << 16, t= (x * 103 >> 10) & 0x000F000F000F000Full;                 // 2 桁ずつを 10 で割る
  x= (t | (x - t * 10) << 8) | 0x3030303030303030ull;
  std::memcpy(p, &x, 8);
 } else
  for (int i= 8; i--; v/= 10) p[i]= char('0' + v % 10);
}

// 絶対値の計算。数は BASE 進の桁を下位から並べた列で、最上位に 0 を置かない (0 は空の列)。
template <u64 BASE> struct Mag {
 static_assert(BASE == 1000000000 || BASE == u64(1) << 32);
 static constexpr bool DECIMAL= BASE == 1000000000;

 template <class T> static Vec from_uint(T x) {
  Vec r;
  for (; x; x= T(x / BASE)) r.push_back(u32(x % BASE));
  return r;
 }
 static int cmp(const Vec& a, const Vec& b) {
  if (a.size() != b.size()) return a.size() < b.size() ? -1 : 1;
  for (std::size_t i= a.size(); i--;)
   if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
  return 0;
 }
 // a[at ..] に b を足す。
 static void add(Vec& a, const Vec& b, std::size_t at= 0) {
  if (a.size() < at + b.size()) a.resize(at + b.size());
  u64 c= 0;
  for (std::size_t i= 0; i < b.size(); ++i) {
   const u64 t= u64(a[at + i]) + b[i] + c;
   a[at + i]= u32(t >= BASE ? t - BASE : t), c= t >= BASE;
  }
  for (std::size_t i= at + b.size(); c && i < a.size(); ++i) c= a[i] == BASE - 1, a[i]= c ? 0 : a[i] + 1;
  if (c) a.push_back(1);
 }
 // a から b を引く (a >= b)。
 static void sub(Vec& a, const Vec& b) {
  assert(cmp(a, b) >= 0);
  u32 c= 0;
  for (std::size_t i= 0; i < b.size(); ++i) {
   const u64 t= u64(b[i]) + c;
   c= a[i] < t, a[i]= u32(a[i] + (c ? BASE : 0) - t);
  }
  for (std::size_t i= b.size(); c; ++i) c= !a[i], a[i]= c ? u32(BASE - 1) : a[i] - 1;
  trim_internal::trim(a);
 }
 static Vec mul_small(const Vec& a, u32 m) {
  Vec r(a.size() + 1);
  u64 c= 0;
  for (std::size_t i= 0; i < a.size(); ++i) c+= u64(a[i]) * m, r[i]= u32(c % BASE), c/= BASE;
  r[a.size()]= u32(c), trim_internal::trim(r);
  return r;
 }
 // a を m で割り、余りを返す。
 static u32 div_small(Vec& a, u32 m) {
  u64 r= 0;
  for (std::size_t i= a.size(); i--;) r= r * BASE + a[i], a[i]= u32(r / m), r%= m;
  trim_internal::trim(a);
  return u32(r);
 }

 // 積
 static constexpr int NAIVE_MUL= 48;  // 短い側がここまでなら素朴な積
 static Vec mul(const Vec& a, const Vec& b) {
  const int n= int(a.size()), m= int(b.size());
  if (std::min(n, m) <= NAIVE_MUL) return naive_mul(a, b);
  const std::size_t len= std::size_t(n) + m - 1;
  const bool square= &a == &b;
  Row ta, tb, rs(3 * len);
  Crt::template each<3>(3, [&]<int T, u32 P>() {
   const u32* pa= residues<P>(a.data(), n, ta);
   Crt::template conv_at<P>(pa, n, square ? pa : residues<P>(b.data(), m, tb), m, 0, int(len), rs.data() + T * len);
  });
  Vec r(len + 1);
  r[len]= u32(carry_out(rs.data(), int(len), r.data())), trim_internal::trim(r);
  return r;
 }
 // 位ごとに積を足す。10^9 進では 8 個足すたびに、8 BASE^2 以上なら 1 つ上の位の 8 BASE に移して 64 bit に収める。
 static Vec naive_mul(const Vec& a, const Vec& b) {
  const int n= int(a.size()), m= int(b.size());
  if (!n || !m) return {};
  Vec r(n + m);
  std::conditional_t<DECIMAL, u64, u128> s= 0;
  for (int k= 0; k < n + m - 1; ++k) {
   int i= std::max(0, k - m + 1);
   const int e= std::min(k + 1, n);
   u64 over= 0;
   for (; DECIMAL && i + 8 <= e; i+= 8) {
    u64 t= 0;
    for (int j= 0; j < 8; ++j) t+= u64(a[i + j]) * b[k - i - j];
    const bool big= (s+= t) >= 8 * BASE * BASE;
    s-= big ? 8 * BASE * BASE : 0, over+= big;
   }
   for (; i < e; ++i) s+= u64(a[i]) * b[k - i];
   r[k]= u32(s % BASE), s= s / BASE + over * 8 * BASE;
  }
  r[n + m - 1]= u32(s), trim_internal::trim(r);
  return r;
 }
 // 桁の列を、素数 P の下の値 (2P 未満) の列として返す。2^30 未満の桁はそのまま使え、2^32 進の桁は剰余を t に作る。
 template <u32 P> static const u32* residues(const u32* a, int n, Row& t) {
  if constexpr (BASE <= u64(1) << 30) return a;
  constexpr u32 q= crt_internal::shoup_quot(1, P);
  t.resize(n), crt_internal::map_row(a, n, t.data(), [](u32 x) { return crt_internal::shoup_mul(x, 1, q, P); });
  return t.data();
 }
 // 3 素数の剰余の表 (1 行 len 個) から係数を求め、桁上げしながら r[0 .. len) に書く。いちばん上から出る桁上げを返す。
 // 係数 c_0 + c_1 Q_0 + c_2 Q_0 Q_1 は、BASE 進の lo + hi BASE に分けて足す。どちらも 2^63 未満。
 static u64 carry_out(const u32* rs, int len, u32* r) {
  using namespace crt_internal;
  constexpr u64 Q0= PRIMES[0], W2= Q0 * PRIMES[1], WL= W2 % BASE, WH= W2 / BASE;
  u64 carry= 0;
  mixed_radix(rs, std::size_t(len), 3, len, [&](const u32 (*c)[BLOCK], int k, int cnt) {
   u64 lo[BLOCK], hi[BLOCK];
   for (int i= 0; i < BLOCK; ++i) lo[i]= c[0][i] + c[1][i] * Q0 + c[2][i] * WL, hi[i]= c[2][i] * WH;
   for (int i= 0; i < cnt; ++i) {
    const u64 t= lo[i] + carry;
    r[k + i]= u32(t % BASE), carry= t / BASE + hi[i];
   }
  });
  return carry;
 }

 // 長さ L (2 の冪) の巡回の積。数を BASE^L - 1 を法として見る。Spectrum は、数を 3 素数で変換しておいたもの (素数ごとに L 個)。
 static int cyclic_len(int need) { return int(std::bit_ceil(unsigned(std::max(need, 128)))); }
 struct Spectrum {
  int L;
  Row v;
  template <u32 P> ZMod<P>* row(int t) { return reinterpret_cast<ZMod<P>*>(v.data()) + std::size_t(t) * L; }
  template <u32 P> const ZMod<P>* row(int t) const { return reinterpret_cast<const ZMod<P>*>(v.data()) + std::size_t(t) * L; }
  Spectrum(const u32* a, int n, int len): L(len), v(3 * std::size_t(len)) {
   Row tmp;
   Crt::template each<3>(3, [&]<int T, u32 P>() {
    u32* d= v.data() + std::size_t(T) * L;
    std::copy_n(residues<P>(a, n, tmp), n, d), std::fill(d + n, d + L, 0), Crt::kernel::forward(row<P>(T), L);
   });
  }
 };
 // a b mod (BASE^L - 1) の L 桁。0 と合同なら、全部の桁が 0 か全部の桁が BASE - 1。a は壊れる。
 static Vec cyclic_mul(Spectrum& a, const Spectrum& b) {
  assert(a.L == b.L);
  const int L= a.L;
  Crt::template each<3>(3, [&]<int T, u32 P>() {
   ZMod<P>* x= a.template row<P>(T);
   Crt::kernel::mul(x, x, b.template row<P>(T), L), Crt::kernel::inverse(x, L);
  });
  Vec r(L);
  wrap(r, 0, carry_out(a.v.data(), L, r.data()));
  return r;
 }
 // r[i] に c を足す。BASE^L = 1 なので、いちばん上から出た桁上げは下の桁に戻す。
 static void wrap(Vec& r, std::size_t i, u64 c) {
  for (; c; i= i + 1 == r.size() ? 0 : i + 1) c+= r[i], r[i]= u32(c % BASE), c/= BASE;
 }
 // r <- a - r mod (BASE^L - 1)。L は r の桁数。
 static void rsub_cyclic(Vec& r, const Vec& a) {
  for (u32& x: r) x= u32(BASE - 1 - x);
  for (std::size_t at= 0; at < a.size(); at+= r.size()) {
   const std::size_t n= std::min(r.size(), a.size() - at);
   u64 c= 0;
   for (std::size_t i= 0; i < n; ++i) {
    const u64 t= u64(r[i]) + a[at + i] + c;
    r[i]= u32(t >= BASE ? t - BASE : t), c= t >= BASE;
   }
   wrap(r, n == r.size() ? 0 : n, c);
  }
 }

 // a を b で割った商 q と余り r (Knuth の D)。a >= b > 0。
 static void knuth(const Vec& a, const Vec& b, Vec& q, Vec& r) {
  const int n= int(a.size()), m= int(b.size());
  if (m == 1) {
   q= a, r= from_uint(div_small(q, b[0]));
   return;
  }
  // 最上位の桁が BASE / 2 以上になるよう、両方を s 倍する。
  const u32 s= u32(BASE / (u64(b[m - 1]) + 1));
  const Vec B= mul_small(b, s);
  Vec A= mul_small(a, s);
  A.resize(n + 1), q.assign(n - m + 1, 0);
  const u64 b1= B[m - 1], b2= B[m - 2];
  for (int j= n - m; j >= 0; --j) {
   u32* const u= A.data() + j;
   const u64 num= u64(u[m]) * BASE + u[m - 1];
   u64 h= num / b1, rest= num % b1;
   while (h >= BASE || u128(h) * b2 > u128(rest) * BASE + u[m - 2]) {
    --h, rest+= b1;
    if (rest >= BASE) break;
   }
   // u -= h B。c は、BASE - 1 から、次の桁から引く分を引いた値 (途中の値がどれも 0 以上になる)。
   u64 c= BASE - 1;
   for (int i= 0; i < m; ++i) c+= (BASE - 1) * (BASE - 1) - h * B[i] + u[i], u[i]= u32(c % BASE), c/= BASE;
   if (u[m] + c < BASE - 1) {  // 1 つ引きすぎたので戻す
    --h, c= 0;
    for (int i= 0; i < m; ++i) c+= u64(u[i]) + B[i], u[i]= u32(c % BASE), c/= BASE;
   }
   u[m]= 0, q[j]= u32(h);
  }
  A.resize(m), trim_internal::trim(A), div_small(A, s);
  r= std::move(A), trim_internal::trim(q);
 }

 // 正規化した (最上位の桁が BASE / 2 以上の) m 桁の B の逆数。X = BASE^(m+P) / B に対して X - 3 < I < X となる整数 I を返す。
 // I は P + 1 桁以下。P が大きいときは、半分の精度の近似 x から Newton 法で 1 段詰める。
 // B の上の h 桁 D だけを使い、E = BASE^(h+p) - D x > 0 として、I = x BASE^(P-p) + floor(x E / BASE^(h+2p-P)) - 1。
 // E < 4 BASE^h と分かっているので、D x は BASE^L - 1 を法として求めれば足りる。E の下の桁は I に効かないので落とす。
 static constexpr int NAIVE_RECIPROCAL= 40;
 static Vec reciprocal(const Vec& B, int P) {
  const int m= int(B.size()), h= std::min(m, P + 2);
  if (P <= NAIVE_RECIPROCAL) {
   Vec num(h + P + 1), I, r;
   num[h + P]= 1, knuth(num, Vec(B.end() - h, B.end()), I, r), sub(I, {1});
   return I;
  }
  const int p= P / 2 + 1, L= cyclic_len(2 * p + 2);
  const Vec x= reciprocal(B, p);
  const Spectrum fx(x.data(), int(x.size()), L);
  Spectrum fd(B.data() + (m - h), h, L);
  Vec E= cyclic_mul(fd, fx);
  for (u32& d: E) d= u32(BASE - 1 - d);
  wrap(E, (h + p) % L, 1), trim_internal::trim(E);
  Vec I(P - p);
  I.insert(I.end(), x.begin(), x.end());
  if (const int cut= std::max(0, h + p - P - 1); int(E.size()) > cut) {
   Spectrum fe(E.data() + cut, int(E.size()) - cut, L);
   Vec T= cyclic_mul(fe, fx);
   T.erase(T.begin(), T.begin() + (h + 2 * p - P - cut)), trim_internal::trim(T), add(I, T);
  }
  sub(I, {1});
  return I;
 }

 // 除数 b で、商が K 桁に収まる割り算をする前計算。同じ数で何度も割るときに使い回せる。
 class Divider {
  Vec b;
  int m, K, P= 0;  // P は商の 1 塊の桁数。0 なら Knuth の D で割る
  u32 s= 1;     // b を s 倍して正規化する
  std::optional<Spectrum> fb, fi;
  // 手間の見積もり。単位は変換の 1 要素の 1 段で、Knuth の D の 1 桁と 1 桁の積がその何倍かは測って決めた。
  static constexpr double KNUTH_COST= DECIMAL ? 5 : 2;
  static double cost_fft(int L) { return double(L) * (std::bit_width(unsigned(L)) + 9); }
  double cost(int p) const {
   double c= (1 + 2 * ((K + p - 1) / p)) * (cost_fft(cyclic_len(2 * p + 2)) + cost_fft(cyclic_len(m + 1)));
   for (; p > NAIVE_RECIPROCAL; p= p / 2 + 1) c+= 5 * cost_fft(cyclic_len(2 * (p / 2 + 1) + 2));
   return c;
  }
 public:
  Divider(const Vec& b_, int K_): b(b_), m(int(b.size())), K(K_) {
   if (std::min(m, K) <= 32) return;
   double best= KNUTH_COST * m * K;
   const auto look= [&](int p) {
    if (p < 32 || p > std::min(K, cyclic_len(m + 1))) return;  // 塊の商は、除数の変換の長さに収める
    if (const double c= cost(p); c < best) best= c, P= p;
   };
   for (int t= 1; t <= 8; ++t) look((K + t - 1) / t);
   for (int l= 64; l / 2 < K; l*= 2) look(l - 1), look(l - 24);
   if (!P) return;
   s= u32(BASE / (u64(b[m - 1]) + 1)), b= mul_small(b, s);
   const Vec I= reciprocal(b, P);
   fb.emplace(b.data(), m, cyclic_len(m + 1)), fi.emplace(I.data(), int(I.size()), cyclic_len(2 * P + 2));
  }
  // a >= b。q と r は a と別のもの。
  void divmod(const Vec& a, Vec& q, Vec& r) const {
   if (!P) return knuth(a, b, q, r);
   // rem に B 未満の余りを持ち、a の続きの t 桁を下に足した cur (< B BASE^t) を B で割る。
   const Vec A= mul_small(a, s);
   int at= std::min(K, int(a.size()) - m + 1);
   Vec rem(A.begin() + at, A.end()), cur;
   q.assign(at, 0);
   while (at) {
    const int t= std::min(P, at);
    at-= t, cur.assign(A.begin() + at, A.begin() + at + t), cur.insert(cur.end(), rem.begin(), rem.end()), trim_internal::trim(cur);
    Vec c;  // この塊の商
    if (int(cur.size()) >= m) {
     // cur の下の m - 1 桁は商に効かないので落とす。
     Spectrum fc(cur.data() + (m - 1), int(cur.size()) - (m - 1), fi->L);
     c= cyclic_mul(fc, *fi), c.erase(c.begin(), c.begin() + (P + 1)), trim_internal::trim(c);
    }
    if (c.empty()) rem= std::move(cur);
    else {
     Spectrum fq(c.data(), int(c.size()), fb->L);
     rem= cyclic_mul(fq, *fb), rsub_cyclic(rem, cur);
     if (rem.back() == BASE - 1) rem.clear();  // 余りは 5 B 未満なので、最上位が BASE - 1 なら 0 のもう 1 つの表し方
     trim_internal::trim(rem);
    }
    while (cmp(rem, b) >= 0) sub(rem, b), add(c, {1});
    std::copy(c.begin(), c.end(), q.begin() + at);
   }
   trim_internal::trim(q), div_small(rem, s), r= std::move(rem);
  }
 };
 // a を b で割った商 q と余り r。b > 0。
 static void divmod(const Vec& a, const Vec& b, Vec& q, Vec& r) {
  if (cmp(a, b) < 0) r= a, q.clear();
  else Divider(b, int(a.size() - b.size()) + 1).divmod(a, q, r);
 }

 // 基数の変換。base は BASE と別の基数で、b は base 進の桁を下位から並べた列。
 // 短いうちは 1 桁ずつ掛けて足し、あとは隣り合う 2 つをまとめる段を繰り返す。
 static constexpr int LEAF= 32;
 static Vec from_base(const Vec& b, u32 base) {
  std::vector<Vec> v;
  for (std::size_t l= 0; l < b.size(); l+= LEAF) {
   Vec& x= v.emplace_back();
   for (std::size_t i= std::min(l + LEAF, b.size()); i-- > l;) {
    u64 c= b[i];
    for (u32& d: x) c+= u64(d) * base, d= u32(c % BASE), c/= BASE;
    if (c) x.push_back(u32(c));
   }
  }
  for (Vec w= v.size() > 1 ? power(base, LEAF) : Vec(); v.size() > 1; w= v.size() > 1 ? mul(w, w) : Vec()) {
   for (std::size_t i= 0; i < v.size(); i+= 2) {
    if (i + 1 < v.size()) {
     Vec x= mul(v[i + 1], w);
     add(x, v[i]), v[i / 2]= std::move(x);
    } else v[i / 2]= std::move(v[i]);
   }
   v.resize((v.size() + 1) / 2);
  }
  return v.empty() ? Vec() : std::move(v[0]);
 }
 static Vec power(u32 base, int e) {
  Vec r= {1};
  while (e--) r= mul_small(r, base);
  return r;
 }
 // base 進の桁の列にする。base^(LEAF 2^j) で割って上と下に分けるのを繰り返す。割る数の前計算は段ごとに 1 つ作って使い回す。
 static Vec to_base(const Vec& a, u32 base) {
  const std::size_t cnt= a.size() * 10706 / 10000 + 2;  // 10^9 進から 2^28 進、2^32 進から 10^9 進のどちらでも足りる桁数
  std::vector<Vec> w;
  for (std::size_t len= LEAF; len < cnt; len*= 2) w.push_back(w.empty() ? power(base, LEAF) : mul(w.back(), w.back()));
  std::vector<std::optional<Divider>> dv(w.size());
  Vec out(std::size_t(LEAF) << w.size());
  auto rec= [&](auto& self, Vec x, int j, std::size_t l) -> void {
   if (j == 0) {
    for (; !x.empty(); ++l) out[l]= div_small(x, base);
    return;
   }
   if (cmp(x, w[j - 1]) < 0) return self(self, std::move(x), j - 1, l);
   if (!dv[j - 1]) dv[j - 1].emplace(w[j - 1], int(w[j - 1].size()));
   Vec q, r;
   dv[j - 1]->divmod(x, q, r), Vec().swap(x);
   self(self, std::move(q), j - 1, l + (std::size_t(LEAF) << (j - 1))), self(self, std::move(r), j - 1, l);
  };
  rec(rec, a, int(w.size()), 0), trim_internal::trim(out);
  return out;
 }

 // 文字列。基数 R は 10 か 16 で、w 文字を 1 塊にする。BASE と合うときは、塊がそのまま桁になる。
 template <int R> static constexpr bool NATIVE= (R == 10) == DECIMAL;
 template <int R> static constexpr int WIDTH= R == 10 ? 9 : NATIVE<16> ? 8 : 7;
 // 数字だけの列から。
 template <int R> static Vec parse(std::string_view s) {
  constexpr int w= WIDTH<R>;
  Vec b((s.size() + w - 1) / w);
  std::size_t e= s.size();
  for (u32& x: b) {
   if (R == 10 && e >= w) x= read8(s.data() + (e - w)) * 10 + u32(s[e - 1] - '0');
   else
    for (std::size_t j= e > w ? e - w : 0; j < e; ++j) x= x * R + u32(R == 10 || s[j] <= '9' ? s[j] - '0' : (s[j] | 32) - 'a' + 10);
   e-= std::min<std::size_t>(e, w);
  }
  trim_internal::trim(b);
  if constexpr (NATIVE<R>) return b;
  else return from_base(b, R == 10 ? 1000000000 : 1u << (4 * WIDTH<16>));
 }
 // out の後ろに書き足す。
 template <int R> static void print(const Vec& a, std::string& out) {
  constexpr int w= WIDTH<R>;
  if constexpr (!NATIVE<R>) return print_blocks<R>(to_base(a, R == 10 ? 1000000000 : 1u << (4 * w)), out);
  else print_blocks<R>(a, out);
 }
 template <int R> static void print_blocks(const Vec& b, std::string& out) {
  constexpr int w= WIDTH<R>;
  if (b.empty()) return out.push_back('0');
  const auto put= [](char* p, u32 x) {
   if constexpr (R == 10) p[0]= char('0' + x / 100000000), write8(p + 1, x % 100000000);
   else
    for (int j= w; j--; x/= R) p[j]= "0123456789ABCDEF"[x % R];
  };
  // いちばん上の塊だけ、先頭の 0 を除く。
  char top[w];
  put(top, b.back());
  int z= 0;
  while (top[z] == '0') ++z;
  const std::size_t st= out.size();
  out.resize(st + b.size() * w - z);
  char* p= out.data() + st;
  std::memcpy(p, top + z, w - z), p+= w - z;
  for (std::size_t i= b.size() - 1; i--; p+= w) put(p, b[i]);
 }

 // 最大公約数 (Lehmer の方法)。上 3 桁の近似で Euclid の商を続けて求め、2x2 の行列にまとめてから全体に掛ける。
 static Vec gcd(Vec a, Vec b) {
  if (cmp(a, b) < 0) a.swap(b);
  Vec q, r;
  while (!b.empty()) {
   const std::size_t k= b.size();
   i128 A= 1, B= 0, C= 0, D= 1;
   if (k > 2 && a.size() == k) {
    const auto top= [k](const Vec& v) { return i128((u128(u64(v[k - 1]) * BASE + v[k - 2])) * BASE + v[k - 3]); };
    // 真の値は、(x + A) / (y + C) と (x + B) / (y + D) の間にある。両方の商が同じ間だけ進む。
    for (i128 x= top(a), y= top(b); y + C > 0 && y + D > 0;) {
     const i128 w= (x + A) / (y + C);
     if (w != (x + B) / (y + D)) break;
     x= std::exchange(y, x - w * y), A= std::exchange(C, A - w * C), B= std::exchange(D, B - w * D);
    }
   }
   if (B == 0) divmod(a, b, q, r), a= std::move(b), b= std::move(r);
   else r= combine(a, A, b, B), b= combine(a, C, b, D), a= std::move(r);
  }
  return a;
 }
 // a A + b B (0 以上と分かっているもの)。|A| と |B| は 2^59 未満。
 static Vec combine(const Vec& a, i128 A, const Vec& b, i128 B) {
  using T= std::conditional_t<DECIMAL, long long, i128>;
  const T base= T(BASE), A0= T(A % base), A1= T(A / base), B0= T(B % base), B1= T(B / base);
  const std::size_t n= std::max(a.size(), b.size());
  const auto at= [](const Vec& v, std::size_t i) { return i < v.size() ? T(v[i]) : T(0); };
  Vec r(n + 1);
  T c= 0, x= 0, y= 0;
  for (std::size_t i= 0; i <= n; ++i) {
   c+= x * A1 + y * B1, x= at(a, i), y= at(b, i), c+= x * A0 + y * B0;
   T d= c % base;
   if (d < 0) d+= base;
   r[i]= u32(d), c= (c - d) / base;
  }
  assert(c == 0), trim_internal::trim(r);
  return r;
 }
};
}  // namespace bigint_internal

// 符号つきの多倍長整数。0 の符号は正。/ と % は C++ と同じ切り捨てで、余りの符号は割られる数に合わせる。
template <unsigned long long BASE> struct BasicBigInt {
 using Mag= bigint_internal::Mag<BASE>;
 bool neg= false;
 std::vector<unsigned> d;  // 絶対値の桁。下位から並べ、最上位に 0 を置かない

 BasicBigInt()= default;
 template <class T> requires std::is_integral_v<T> BasicBigInt(T v) {
  using U= std::conditional_t<(sizeof(T) > 8), unsigned __int128, unsigned long long>;
  if constexpr (std::is_signed_v<T>) neg= v < 0;
  d= Mag::from_uint(neg ? U(0) - U(v) : U(v));
 }
 // 10 進の文字列から。2^32 進のほうは 16 進で読み書きするので、紛れないよう from_decimal と from_hex だけにする。
 explicit BasicBigInt(const std::string& s) requires(Mag::DECIMAL): BasicBigInt(from_decimal(s)) {}

 // 文字列から。符号 ('+' と '-' を何個でも) を受け、先頭の 0 は無視する。16 進は "0x" と "0X" の接頭辞も受け、大文字と小文字のどちらでもよい。
 static BasicBigInt from_decimal(std::string_view s) { return parse<10>(s); }
 static BasicBigInt from_hex(std::string_view s) { return parse<16>(s); }
 // 文字列へ。先頭に 0 を付けず、0 は "0"。16 進の文字は大文字。
 std::string to_decimal() const { return print<10>(); }
 std::string to_hex() const { return print<16>(); }
 std::string to_string() const requires(Mag::DECIMAL) { return to_decimal(); }
 // Scanner と Printer と stream の演算子が使う形。10^9 進なら 10 進、2^32 進なら 16 進で読み書きする。
 static constexpr int RADIX= Mag::DECIMAL ? 10 : 16;
 static BasicBigInt read(std::string_view s) { return parse<RADIX>(s); }
 void write(std::string& out) const {
  if (neg) out.push_back('-');
  Mag::template print<RADIX>(d, out);
 }

 bool is_zero() const { return d.empty(); }
 void normalize() {
  bigint_internal::trim(d);
  if (d.empty()) neg= false;
 }
 BasicBigInt abs() const { return with_sign(d, false); }
 BasicBigInt operator-() const { return with_sign(d, !neg); }

 friend int cmp(const BasicBigInt& a, const BasicBigInt& b) {
  if (a.neg != b.neg) return a.neg ? -1 : 1;
  const int c= Mag::cmp(a.d, b.d);
  return a.neg ? -c : c;
 }
 friend bool operator==(const BasicBigInt& a, const BasicBigInt& b) { return a.neg == b.neg && a.d == b.d; }
 friend bool operator!=(const BasicBigInt& a, const BasicBigInt& b) { return !(a == b); }
 friend bool operator<(const BasicBigInt& a, const BasicBigInt& b) { return cmp(a, b) < 0; }
 friend bool operator>(const BasicBigInt& a, const BasicBigInt& b) { return cmp(a, b) > 0; }
 friend bool operator<=(const BasicBigInt& a, const BasicBigInt& b) { return cmp(a, b) <= 0; }
 friend bool operator>=(const BasicBigInt& a, const BasicBigInt& b) { return cmp(a, b) >= 0; }

 BasicBigInt& operator+=(const BasicBigInt& b) { return add(b, b.neg); }
 BasicBigInt& operator-=(const BasicBigInt& b) { return add(b, !b.neg); }
 BasicBigInt& operator*=(const BasicBigInt& b) { return *this= *this * b; }
 BasicBigInt& operator/=(const BasicBigInt& b) { return *this= *this / b; }
 BasicBigInt& operator%=(const BasicBigInt& b) { return *this= *this % b; }
 friend BasicBigInt operator+(BasicBigInt a, const BasicBigInt& b) { return std::move(a+= b); }
 friend BasicBigInt operator-(BasicBigInt a, const BasicBigInt& b) { return std::move(a-= b); }
 friend BasicBigInt operator*(const BasicBigInt& a, const BasicBigInt& b) { return with_sign(&a == &b ? Mag::mul(a.d, a.d) : Mag::mul(a.d, b.d), a.neg != b.neg); }
 // 商と余り。b は 0 でないこと。
 friend void divmod(const BasicBigInt& a, const BasicBigInt& b, BasicBigInt& q, BasicBigInt& r) {
  assert(!b.d.empty());
  std::vector<unsigned> x, y;
  Mag::divmod(a.d, b.d, x, y);
  const bool nq= a.neg != b.neg, nr= a.neg;
  q= with_sign(std::move(x), nq), r= with_sign(std::move(y), nr);
 }
 friend BasicBigInt operator/(const BasicBigInt& a, const BasicBigInt& b) {
  BasicBigInt q, r;
  divmod(a, b, q, r);
  return q;
 }
 friend BasicBigInt operator%(const BasicBigInt& a, const BasicBigInt& b) {
  BasicBigInt q, r;
  divmod(a, b, q, r);
  return r;
 }
 // |a| と |b| の最大公約数。gcd(0, 0) = 0。
 friend BasicBigInt gcd(const BasicBigInt& a, const BasicBigInt& b) { return with_sign(Mag::gcd(a.d, b.d), false); }

 friend std::ostream& operator<<(std::ostream& os, const BasicBigInt& v) {
  std::string s;
  v.write(s);
  return os << s;
 }
 friend std::istream& operator>>(std::istream& is, BasicBigInt& v) {
  std::string s;
  if (is >> s) v= read(s);
  return is;
 }

 // 絶対値の桁 d に符号を付けた数。d が 0 なら符号は付けない。
 static BasicBigInt with_sign(std::vector<unsigned> d, bool neg) {
  BasicBigInt r;
  r.neg= neg && !d.empty(), r.d= std::move(d);
  return r;
 }
private:
 // |b| に符号 bneg を付けて足す。
 BasicBigInt& add(const BasicBigInt& b, bool bneg) {
  if (neg == bneg) Mag::add(d, b.d);
  else if (Mag::cmp(d, b.d) >= 0) Mag::sub(d, b.d);
  else {
   std::vector<unsigned> t= b.d;
   Mag::sub(t, d), d= std::move(t), neg= bneg;
  }
  if (d.empty()) neg= false;
  return *this;
 }
 template <int R> static BasicBigInt parse(std::string_view s) {
  bool neg= false;
  for (; !s.empty() && (s[0] == '-' || s[0] == '+'); s.remove_prefix(1)) neg^= s[0] == '-';
  if (R == 16 && s.size() >= 2 && s[0] == '0' && (s[1] | 32) == 'x') s.remove_prefix(2);
  s.remove_prefix(std::min(s.find_first_not_of('0'), s.size()));
  return with_sign(Mag::template parse<R>(s), neg);
 }
 template <int R> std::string print() const {
  std::string s(neg, '-');
  Mag::template print<R>(d, s);
  return s;
 }
};
