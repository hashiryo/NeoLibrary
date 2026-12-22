#pragma once
// 形式的冪級数の道具。係数の型 K は std::vector<K> で受け、先頭 n 項だけを求める。
// 核はテンプレート引数 Conv で受ける。Conv を省くと、include した核のうち K を受け持つ既定の核になる (convolve.hpp の kernel_t を参照)。
// どれも先頭の BASE 項を漸化式で求め、そこから Newton 法で項の数を倍々に伸ばす。1 段は巡回の積だけで書き、変換を使い回す (spectrum.hpp)。
// 核が変換の口を持つときは、最後の段だけ、求める項を前半と後半に分けて半分の長さの変換で回す。割り算は、もっと細かい区画に分ける。
// 以下、θ f は x f' (i 次の係数の i 倍) を表す。名前の最後が _to の関数は、結果を呼ぶ側の配列に書く。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/spectrum.hpp"
#include "neo/base/core/poly/elementwise.hpp"
#include "neo/base/core/util/alloc.hpp"

namespace fps {
namespace fps_internal {
constexpr int BASE= 32;
template <class K> using Buf= std::vector<K, alloc_internal::AllocNoInit<K>>;
// 要素ごとの計算を 8 レーンで回してよいか。AVX2 の核を選んだときだけにし、スカラーの核なら AVX2 の命令を使わない。
template <class Conv, class K> constexpr bool lanes= requires { requires kernel_t<Conv, K>::LANES == 8; };
// n 以上で 2 BASE 以上の 2 冪。
inline int length(int n) {
 int l= 2 * BASE;
 while (l < n) l*= 2;
 return l;
}
// Σ_{lo <= j <= hi} a[j] b[i - j]。
template <class K> K dot(const K* a, const K* b, int i, int lo, int hi) {
 K s= K();
 for (int j= lo; j <= hi; ++j) s+= a[j] * b[i - j];
 return s;
}
// p / f の先頭 n 項を q[0..n) に書く (O(n^2))。
template <class K> void small_div(const K* p, int np, const K* f, int nf, int n, K* q) {
 const K c= f[0].inv();
 for (int i= 0; i < n; ++i) q[i]= ((i < np ? p[i] : K()) - dot(f, q, i, 1, std::min(i, nf - 1))) * c;
}
// a (c 項) と b の積の先頭 c 項。B は b の長さ l の変換。c が l / 4 以下なら、b を c 項で切って、短い変換を B に作り直す。
// 変換が 1 本増えても長さが半分以下になる。段の項の数が 2 の冪でない最後の段で効く。
template <class Conv, class K> const K* head(Spectrum<Conv, K> T, const K* a, int c, Spectrum<Conv, K> B, const K* b, int l) {
 if (4 * c <= l) {
  for (l= 16; l < 2 * c;) l*= 2;
  B.assign(b, c, l);
 }
 return T.times(a, c, B, l, 0, c);
}
// 1 / f の先頭 n 項を g[0..n) に書く。G と T は、n 以上の 2 冪の長さの区画。
// f g = 1 + x^m e なら g (2 - f g) = g - x^m g e なので、g の [m, 2 m) は -(g e) の先頭になる。
template <class Conv, class K> void inv_to(const K* f, int nf, int n, K* g, Spectrum<Conv, K> G, Spectrum<Conv, K> T) {
 const K one= K(1);
 small_div(&one, 1, f, nf, std::min(n, BASE), g);
 for (int m= BASE; m < n; m*= 2) {
  const int c= std::min(m, n - m), l= 2 * m;
  G.assign(g, m, l);
  const K* e= head(T, T.times(f, std::min(nf, m + c), G, l, m, m + c), c, G, g, l);
  add_sub<lanes<Conv, K>>(g + m, c, nullptr, nullptr, e);
 }
}
// p / f の先頭 n 項を q[0..n) に書く。q は p と同じでもよい。
// 商を k 項ずつの区画 q_0, q_1, ... に分けて前から求める。1 / f は k 項だけ要る。W_t を f の (t - 1) k 次から 2 k 項の窓とすると、f q の区画 j は Σ_{i < j} W_{j-i} q_i の [k, 2 k) に出る。中身が 0 の窓は飛ばす。
// 長さ 2 k の変換は、区画が B 個で 5 B + 3 本 (1 / f の分を含む)、積は B (B + 1) / 2 個。k は 2 冪なので、区画が 7 つまでになる最小の k を選ぶ。変換を使い回せない核では、2 つに分ける。
// f の次数 d が k / 2 以下なら、区画 j に届くのは q_{j-1} の末尾 d 項だけなので、その d 項と f の短い積で済ませる。窓を覚えないので、区画は 4 d 項ほどに縮めて、いくつに分けてもよい。
template <class Conv, class K> void div_to(const K* p, int np, const K* f, int nf, int n, K* q) {
 using S= Spectrum<Conv, K>;
 constexpr bool SIMD= lanes<Conv, K>;
 const int d= nf - 1;
 if (n <= BASE || d == 0) return small_div(p, np, f, nf, n, q);
 int k= S::TRANS ? BASE : std::max(BASE, (n + 1) / 2), tl= 16;
 while (7 * k < n) k*= 2;
 const bool tail= 2 * d <= k;
 while (tl < 2 * d) tl*= 2;
 if (tail) k= std::min(k, std::max(BASE, 2 * tl));
 const int B= (n + k - 1) / k, w= tail ? 1 : std::min(B - 1, (nf + k - 1) / k), l= 2 * k;
 typename S::Area area(l, tail ? 3 : B + w);
 S H= area[0], W[8], Q[8];
 for (int t= 1; t <= w; ++t) W[t]= area[t];
 for (int t= 0; t < (tail ? 1 : B - 1); ++t) Q[t]= area[w + 1 + t];
 inv_to(f, std::min(nf, k), k, W[1].data(), H, Q[0]), H.assign(W[1].data(), k, l);
 if (tail) W[1].assign(f, nf, tl);
 else
  for (int t= 1; t <= w; ++t) W[t].assign(f + (t - 1) * k, std::min(nf - (t - 1) * k, l), l);
 for (int j= 0; j < B; ++j) {
  const int lo= j * k, c= std::min(k, n - lo), e= std::clamp(np - lo, 0, c);  // e は、p の届く項の数
  // 最後の区画は、もう使わない所で求める。W_{B-1} は q_0 としか掛けない。
  S x= tail ? Q[0] : j < B - 1 ? Q[j] : w == j ? W[j] : Q[0], a[8];
  const K* s= nullptr;  // f q の区画 j の、先頭 m 項
  int m= 0;
  if (j && tail) s= x.times(q + lo - d, d, W[1], tl, d, 2 * d), m= std::min(d, c);
  else if (j) {
   const int terms= std::min(j, w);
   for (int i= 0; i < terms; ++i) a[i]= W[terms - i];
   s= x.sum(a, Q + (j - terms), terms, l, k, l), m= c;
  }
  K* r= x.data();
  const K* u= p + std::min(lo, np);
  const int both= std::min(e, m);
  add_sub<SIMD>(r, both, u, nullptr, s);
  if (m > e) add_sub<SIMD>(r + e, m - e, nullptr, nullptr, s + e);
  else std::copy(u + m, u + e, r + m);
  std::fill(r + std::max(e, m), r + c, K());
  const K* y= x.times(r, c, H, l, 0, c);
  std::copy(y, y + c, q + lo);
  if (!tail && j < B - 1) Q[j].assign(q + lo, k, l);
 }
}
// θ f = d (n 項) となる f の exp の定数倍を g[0..n) に書く。定数 g[0] (0 でない) は、呼ぶ側が入れておく。
// 段の初めに、g は m 項、h = 1 / g は q = m / 2 項まで分かっていて、H は h の長さ m の変換。h を m 項に伸ばしてから、g を伸ばす。
// d の先頭 m 項を D とすると、g D - θ g は x^m e の形になり、θ (f - log g) の [m, 2 m) は d の [m, 2 m) に h e を足したもの。g の残りは g (f - log g) の先頭になる。
// g D を x^m - 1 で割った余り r は θ g + e なので、h r の先頭 m 項は D + h e になる。
template <class Conv, class K> void exp_to(const K* d, int n, K* g) {
 using S= Spectrum<Conv, K>;
 constexpr bool SIMD= lanes<Conv, K>;
 const int small= std::min(n, BASE);
 K iv[BASE];
 std::fill(iv, iv + BASE, K(1)), div_index(iv + 1, small - 1, 1);
 for (int i= 1; i < small; ++i) g[i]= dot(d, g, i, 1, i) * iv[i];
 if (n <= BASE) return;
 const int len= length(n);
 typename S::Area area(len, 3);
 K *h= area[0].data(), one= K(1);
 S H(h + len / 2), G= area[1], T= area[2];
 small_div(&one, 1, g, BASE, BASE / 2, h), H.assign(h, BASE / 2, BASE);
 // t の c 項を θ (f - log g) の [m, m + c) に直し、添字で割る。
 const auto correct= [&](K* t, int m, int c) { add_sub<SIMD>(t, c, t, d + m, d), div_index<SIMD>(t, c, m); };
 int m= BASE;
 for (; S::TRANS ? 2 * m < n : m < n; m*= 2) {
  const int q= m / 2, c= std::min(m, n - m), l= 2 * m;
  G.assign(g, m, m);
  const K* t= T.times(T.product(G, H, m, q, m), q, H, m, 0, q);
  add_sub<SIMD>(h + q, q, nullptr, nullptr, t), H.assign(h, m, l), T.relay(d, G, H, m, c), correct(T.data(), m, c);
  G.extend(g, m), t= T.times(T.data(), c, G, l, 0, c), std::copy(t, t + c, g + m);
 }
 if constexpr (S::TRANS) {
  // 最後の段。g も h も r も前半 (q 項) と後半に分け、長さ m の変換だけで回す。伸ばす項 c が q 以下なら、前半だけで足りる。
  const int q= m / 2, c= n - m, c0= std::min(c, q);
  S A(G.data() + m), R(T.data() + m), E(h);
  if (m == BASE) G.assign(g, q, m);  // それ以外では、g の前半の変換が G に残っている
  A.assign(g, m, m);
  const K* r= T.times(d, m, A, m, 0, m);
  if (c > q) E.assign(E.product(A, H, m, q, m), q, m);  // (g h)[q, m)
  R.assign(r, q, m);
  if (c > q) {
   E.product(E, R, m, 0, q), add_sub<SIMD>(h, q, r + q, nullptr, h), E.times(h, q, H, m, 0, q);
  }
  K* s= R.data();
  R.product(R, H, m, 0, c > q ? m : q);
  if (c > q) add_sub<SIMD>(s + q, c - q, s + q, h, nullptr);
  correct(s, m, c);
  if (c > q) std::fill(h, h + q, K()), std::copy(s + q, s + c, h + q), E.assign(h, c, m);
  R.assign(s, c0, m);
  if (c > q) {
   const S a[]= {A, G}, b[]= {R, E};
   r= T.sum(a, b, 2, m, q, c), std::copy(r, r + (c - q), g + m + q);
  }
  R.product(R, G, m, 0, c0), std::copy(s, s + c0, g + m);
 }
}
// u の先頭 n 項の平方根を s[0..n) に書く。r は u[0] の平方根。
// 段の初めに、s は m 項、h = 1 / (2 s) は q = m / 2 項まで分かっていて、H は h の長さ m の変換。s の残りは (u - s^2) h の先頭になる。
// h の方は、s h = 1 / 2 + x^q e とすると、残りが -2 h e の先頭になる。
template <class Conv, class K> void sqrt_to(const K* u, int nu, K r, int n, K* s) {
 using S= Spectrum<Conv, K>;
 constexpr bool SIMD= lanes<Conv, K>;
 const K half= K(2).inv(), c0= half * r.inv();
 s[0]= r;
 for (int i= 1; i < std::min(n, BASE); ++i) s[i]= ((i < nu ? u[i] : K()) - dot(s, s, i, 1, i - 1)) * c0;
 if (n <= BASE) return;
 // どの段の変換も、長さは length(n) / 2 まで。
 typename S::Area area(length(n) / 2, 4);
 S T= area[1], F= area[2], H= area[3];
 K *h= area[0].data(), *w= T.data();
 small_div(&half, 1, s, BASE, BASE / 2, h), H.assign(h, BASE / 2, BASE);
 for (int m= BASE; m < n; m*= 2) {
  const int q= m / 2, c= std::min(m, n - m), l= 2 * m;
  const bool last= S::TRANS && l >= n;
  F.assign(s, m, m);
  if (!last) {
   const K* t= T.times(T.product(F, H, m, q, m), q, H, m, 0, q);
   add_sub<SIMD>(h + q, q, nullptr, nullptr, t), add_sub<SIMD>(h + q, q, h + q, h + q, nullptr), H.assign(h, m, l);
  }
  // w = (u - s^2)[m, m + c)。s^2 の先頭 m 項は u なので、x^m - 1 で割った余りから引けば残る。
  const K* t= T.cyclic(F, F, m, c);
  add_sub<SIMD>(w, c, nullptr, nullptr, t), add_sub<SIMD>(w, std::min(c, nu), w, u, nullptr);
  if (nu > m) add_sub<SIMD>(w, std::min(c, nu - m), w, u + m, nullptr);
  if (!last) t= T.times(w, c, H, l, 0, c), std::copy(t, t + c, s + m);
  else {  // w / (2 s) を前半 (q 項) と後半に分け、長さ m の変換だけで回す
   const int b= std::min(c, q);
   S E(h);
   t= E.times(w, b, H, m, 0, b), std::copy(t, t + b, s + m);
   if (c > q) {
    E.assign(s + m, q, m), t= E.product(E, F, m, q, c);
    add_sub<SIMD>(h, c - q, w + q, nullptr, t), add_sub<SIMD>(h, c - q, h, nullptr, t);
    t= E.times(h, c - q, H, m, 0, c - q), std::copy(t, t + (c - q), s + m + q);
   }
  }
 }
}
// 0 でない c の平方根のうち、値の小さい方を r に入れる。無ければ false。法は奇素数。
// 1 回しか呼ばないので、速い sqrt_mod.hpp (展開すると 8 KB) は読まず、Cipolla の方法を短く書く。
template <class K> bool small_root(K c, K& r) {
 unsigned long long e= K::mod() / 2;
 if (c.pow(e) != K(1)) return false;
 K a= K(), w= -c;
 for (; w != K() && w.pow(e) == K(1); w= a * a - c) a+= K(1);
 // w = a^2 - c が平方でなければ、(a + √w)^{(P + 1) / 2} が c の平方根になる。w = 0 なら a がそうなので、そのまま使う。
 K x= K(1), y= K(), u= a, v= K(1);
 for (++e; e && w != K(); e/= 2) {
  if (e % 2) {
   const K t= x * u + y * v * w;
   y= x * v + y * u, x= t;
  }
  const K t= u * u + v * v * w;
  v*= u + u, u= t;
 }
 r= w == K() ? a : x;
 if (r.val() > K::mod() / 2) r= -r;
 return true;
}
}  // namespace fps_internal

// f の先頭 n 項の逆数 g (f g = 1 mod x^n)。f[0] は逆元を持つこと。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> inv(const std::vector<K>& f, int n) {
 assert(n >= 1 && !f.empty() && f[0] != K());
 std::vector<K> g(n);
 typename Spectrum<Conv, K>::Area area(fps_internal::length(n), 2);
 return fps_internal::inv_to(f.data(), int(f.size()), n, g.data(), area[0], area[1]), g;
}

// p / f の先頭 n 項。f[0] は逆元を持つこと。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> div(const std::vector<K>& p, const std::vector<K>& f, int n) {
 assert(n >= 1 && !f.empty() && f[0] != K());
 std::vector<K> q(n);
 return fps_internal::div_to<Conv>(p.data(), int(p.size()), f.data(), int(f.size()), n, q.data()), q;
}

// f の先頭 n 項の log (f[0] = 1)。θ log f = θ f / f。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> log(const std::vector<K>& f, int n) {
 constexpr bool SIMD= fps_internal::lanes<Conv, K>;
 assert(n >= 1 && !f.empty() && f[0] == K(1));
 const int nf= std::min(int(f.size()), n);
 std::vector<K> g(n);
 mul_index<SIMD>(g.data(), f.data(), nf, 0), fps_internal::div_to<Conv>(g.data(), nf, f.data(), nf, n, g.data()), div_index<SIMD>(g.data() + 1, n - 1, 1);
 return g;
}

// f の先頭 n 項の exp (f[0] = 0)。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> exp(const std::vector<K>& f, int n) {
 assert(n >= 1 && (f.empty() || f[0] == K()));
 const int nf= std::min(int(f.size()), n);
 fps_internal::Buf<K> d(n);
 mul_index<fps_internal::lanes<Conv, K>>(d.data(), f.data(), nf, 0), std::fill(d.begin() + nf, d.end(), K());
 std::vector<K> g(n);
 g[0]= K(1), fps_internal::exp_to<Conv>(d.data(), n, g.data());
 return g;
}

// f の先頭 n 項の k 乗。f[0] = 0 のときは、0 でない最初の次数を v として x^{v k} を外に出し、残り u を exp(k log u) で作る。0^0 は 1 とする。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> pow(const std::vector<K>& f, unsigned long long k, int n) {
 assert(n >= 1);
 std::vector<K> g(n);
 if (k == 0) {
  g[0]= K(1);
  return g;
 }
 int v= 0;
 while (v < int(f.size()) && f[v] == K()) ++v;
 if (v == int(f.size())) return g;                            // f = 0
 if (v > 0 && k > (unsigned long long)(n - 1) / v) return g;  // x^{v k} が n 次以上
 const int s= v * int(k), m= n - s, nu= std::min(int(f.size()) - v, m);
 // θ (k log u) = k θ u / u は u の定数倍で変わらず、そのまま exp_to に渡せる。
 fps_internal::Buf<K> d(m);
 mul_index<fps_internal::lanes<Conv, K>>(d.data(), f.data() + v, nu, 0, K(k)), fps_internal::div_to<Conv>(d.data(), nu, f.data() + v, nu, m, d.data());
 K c= f[v], ck= K(1);
 for (unsigned long long e= k; e; e>>= 1, c*= c)
  if (e & 1) ck*= c;
 g[s]= ck, fps_internal::exp_to<Conv>(d.data(), m, g.data() + s);
 return g;
}

// f の先頭 n 項の平方根。平方根が無ければ空を返す。
// 先頭が 0 のときは、0 でない最初の次数 v が偶数なら x^{v/2} を外に出す (v が奇数なら無い)。
// 残りの定数の平方根は、K が ZMod なら値の小さい方を取り (無ければ空)、それ以外の型では定数が 1 のときだけ扱う。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> sqrt(const std::vector<K>& f, int n) {
 assert(n >= 1);
 int v= 0;
 while (v < int(f.size()) && f[v] == K()) ++v;
 if (v == int(f.size())) return std::vector<K>(n);  // 0 の平方根は 0
 if (v & 1) return {};                             // 位数が奇数なら無い
 std::vector<K> s(n);
 if (v / 2 >= n) return s;
 K r= K(1);
 if constexpr (is_zmod_v<K>) {
  if (!fps_internal::small_root(f[v], r)) return {};
 } else assert(f[v] == K(1));
 return fps_internal::sqrt_to<Conv>(f.data() + v, int(f.size()) - v, r, n - v / 2, s.data() + v / 2), s;
}
}  // namespace fps
