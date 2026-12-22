#pragma once
// 形式的冪級数の道具。係数の型 K は std::vector<K> で受け、先頭 n 項だけを求める。
// 核はテンプレート引数 Conv で受ける。Conv を省くと、include した核のうち K を受け持つ既定の核になる (convolve.hpp の kernel_t を参照)。
// どれも先頭の BASE 項を漸化式で求め、そこから Newton 法で項の数を倍々に伸ばす。m 項から 2 m 項への段は、長さ 2 m の巡回の積だけで書き、変換を使い回す (spectrum.hpp)。
// 以下、θ f は x f' (i 次の係数の i 倍) を表す。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/spectrum.hpp"
#include "neo/base/core/nt/inverse_table.hpp"
#include "neo/base/core/nt/sqrt_mod.hpp"

namespace fps {
namespace fps_internal {
constexpr int BASE= 32;
// Σ_{lo <= j <= hi} a[j] b[i - j]。
template <class K> K dot(const std::vector<K>& a, const std::vector<K>& b, int i, int lo, int hi) {
 K s= K();
 for (int j= lo; j <= hi; ++j) s+= a[j] * b[i - j];
 return s;
}
// p / f の先頭 n 項を q[0..n) に書く (O(n^2))。c = 1 / f[0]。
template <class K> void small_div(const std::vector<K>& p, const std::vector<K>& f, K c, int n, std::vector<K>& q) {
 for (int i= 0; i < n; ++i) q[i]= ((i < int(p.size()) ? p[i] : K()) - dot(f, q, i, 1, std::min(i, int(f.size()) - 1))) * c;
}
// 長さ l の段で、積の先頭 c 項だけを使うとき、掛ける列を c 項で切って短い変換で作り直す方が速いか。
// 作り直すと変換が 1 本増えるが、長さが l / 2 以下になる。段の項の数が 2 の冪でない最後の段で効く。
constexpr bool short_head(int c, int l) { return 4 * c <= l; }
// a (c 項) と b の積の先頭 c 項。B は b の長さ l の変換で、short_head なら B を使わずに b を c 項で切って掛ける。T は作業場。
template <class Conv, class K> const K* head(Spectrum<Conv, K>& T, const K* a, int c, const Spectrum<Conv, K>& B, const K* b, int l) {
 if (!short_head(c, l)) return T.times(a, c, B, l, 0, c);
 int s= 16;
 while (s < 2 * c) s*= 2;
 Spectrum<Conv, K> S;
 return S.assign(b, c, s), T.times(a, c, S, s, 0, c);
}
// g = 1 / f の先頭 m 項を m2 項に伸ばす (m2 <= 2 m)。G は g の m 項の長さ 2 m の変換、e は (f g)[m, m2) で、T は作業場。
// f g = 1 + x^m e なので g (2 - f g) = g - x^m g e となり、g の [m, m2) は -(g e) の先頭になる。
template <class Conv, class K> void extend_inv(Spectrum<Conv, K>& T, const K* e, const Spectrum<Conv, K>& G, int m, int m2, std::vector<K>& g) {
 e= head(T, e, m2 - m, G, g.data(), 2 * m);
 for (int i= m; i < m2; ++i) g[i]= -e[i - m];
}
}  // namespace fps_internal

// f の先頭 n 項の逆数 g (f g = 1 mod x^n)。f[0] は逆元を持つこと。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> inv(const std::vector<K>& f, int n) {
 using namespace fps_internal;
 assert(n >= 1 && !f.empty() && f[0] != K());
 std::vector<K> g(n);
 small_div({K(1)}, f, f[0].inv(), std::min(n, BASE), g);
 Spectrum<Conv, K> G, T;
 for (int m= BASE; m < n; m*= 2) {
  const int m2= std::min(2 * m, n);
  G.assign(g.data(), m, 2 * m), extend_inv(T, T.times(f.data(), std::min(int(f.size()), m2), G, 2 * m, m, m2), G, m, m2, g);
 }
 return g;
}

// p / f の先頭 n 項。f[0] は逆元を持つこと。
// 1 / f は m = ceil(n / 2) 項だけ求める。q = p / f の先頭 m 項を作り、p - f q の [m, n) にもう一度 1 / f を掛けて残りにする。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> div(const std::vector<K>& p, const std::vector<K>& f, int n) {
 using namespace fps_internal;
 assert(n >= 1 && !f.empty() && f[0] != K());
 std::vector<K> q(n);
 if (n <= BASE) return small_div(p, f, f[0].inv(), n, q), q;
 const int m= (n + 1) / 2, np= int(p.size());
 int l= 2 * BASE;
 while (l < n) l*= 2;
 Spectrum<Conv, K> F, G, T;
 G.assign(inv<Conv>(f, m).data(), m, l), F.assign(f.data(), std::min(int(f.size()), n), l);
 const K* t= T.times(p.data(), std::min(np, m), G, l, 0, m);
 std::copy(t, t + m, q.begin()), t= T.times(t, m, F, l, m, n);
 for (int i= m; i < n; ++i) q[i]= (i < np ? p[i] : K()) - t[i - m];
 t= T.times(q.data() + m, n - m, G, l, 0, n - m), std::copy(t, t + (n - m), q.begin() + m);
 return q;
}

// f の先頭 n 項の log (f[0] = 1)。θ log f = θ f / f。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> log(const std::vector<K>& f, int n) {
 assert(n >= 1 && !f.empty() && f[0] == K(1));
 std::vector<K> d(std::min(int(f.size()), n));
 for (int i= 0; i < int(d.size()); ++i) d[i]= f[i] * K(i);
 std::vector<K> g= div<Conv>(d, f, n);
 const std::vector<K> iv= inverse_table<K>(n);
 for (int i= 0; i < n; ++i) g[i]*= iv[i];
 return g;
}

// f の先頭 n 項の exp (f[0] = 0)。g = exp f と h = 1 / g を並べて伸ばす。
// 先頭 m 項が揃った g に対して、θ g - g θ f (θ f は先頭 m 項) は x^m から始まる。その係数に -h を掛けたものが θ (f - log g) の f を除いた分で、g の残りは g (f - log g) の先頭になる。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> exp(const std::vector<K>& f, int n) {
 using namespace fps_internal;
 assert(n >= 1 && (f.empty() || f[0] == K()));
 const std::vector<K> iv= inverse_table<K>(n);
 std::vector<K> g(n), h(n), d(n);
 for (int i= std::min(int(f.size()), n); i--;) d[i]= f[i] * K(i);
 g[0]= K(1);
 for (int i= 1; i < std::min(n, BASE); ++i) g[i]= dot(d, g, i, 1, i) * iv[i];
 if (n <= BASE) return g;
 small_div({K(1)}, g, K(1), BASE, h);
 Spectrum<Conv, K> G, H, T;
 G.assign(g.data(), BASE, 2 * BASE);
 for (int m= BASE;; m*= 2) {
  const int m2= std::min(2 * m, n), l= 2 * m, c= m2 - m;
  if (m2 < n || !short_head(c, l)) H.assign(h.data(), m, l);
  // t = (g θ f)[m, m2)。[0, m) は θ g と分かっている。
  T.assign(d.data(), m, m);
  const K* t= T.product_above(T, G, m, m2, [&](int i) { return g[i] * K(i); });
  t= head(T, t, c, H, h.data(), l);
  for (int i= m; i < m2; ++i) g[i]= (d[i] + t[i - m]) * iv[i];
  t= head(T, g.data() + m, c, G, g.data(), l), std::copy(t, t + c, g.begin() + m);
  if (m2 == n) return g;
  G.assign(g.data(), l, 2 * l), extend_inv(T, T.product(G, H, l, m, l), H, m, l, h);
 }
}

// f の先頭 n 項の k 乗。f[0] = 0 のときは、0 でない最初の次数を v として x^{v k} を外に出し、
// 残り (先頭が 1) を exp(k log) で作る。0^0 は 1 とする。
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
 const int sk= v * int(k), m= n - sk;
 K c= f[v], ck= K(1);
 std::vector<K> u(std::min(int(f.size()) - v, m));
 const K ci= c.inv();
 for (int i= 0; i < int(u.size()); ++i) u[i]= f[v + i] * ci;  // u[0] = 1
 u= log<Conv>(u, m);
 for (K& x: u) x*= K(k);
 u= exp<Conv>(u, m);
 for (unsigned long long e= k; e; e>>= 1, c*= c)
  if (e & 1) ck*= c;
 for (int i= 0; i < m; ++i) g[sk + i]= u[i] * ck;
 return g;
}

// f の先頭 n 項の平方根。平方根が無ければ空を返す。
// 先頭が 0 のときは、0 でない最初の次数 v が偶数なら x^{v/2} を外に出す (v が奇数なら無い)。
// 残りの定数 c の平方根は、K が ZMod なら sqrt_mod で求め (無ければ空)、それ以外の型では c = 1 のときだけ扱う。
// 外に出した残り u の平方根 s は、1 / s と並べて伸ばす。先頭 m 項が揃った s に対して、s の残りは (u - s^2) / (2 s) の先頭になる。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> sqrt(const std::vector<K>& f, int n) {
 using namespace fps_internal;
 assert(n >= 1);
 int v= 0;
 while (v < int(f.size()) && f[v] == K()) ++v;
 if (v == int(f.size())) return std::vector<K>(n);  // 0 の平方根は 0
 if (v & 1) return {};                             // 位数が奇数なら無い
 const int half= v / 2, N= n - half;
 if (N <= 0) return std::vector<K>(n);
 K r0= K(1);
 if constexpr (is_zmod_v<K>) {
  const long long r= sqrt_mod(f[v].val(), K::mod());
  if (r < 0) return {};
  r0= K(r);
 } else assert(f[v] == K(1));
 std::vector<K> u(N), s(N), h(N);
 std::copy(f.begin() + v, f.begin() + v + std::min(N, int(f.size()) - v), u.begin());
 const K i2= K(2).inv(), c= r0.inv();
 s[0]= r0;
 for (int i= 1; i < std::min(N, BASE); ++i) s[i]= (u[i] - dot(s, s, i, 1, i - 1)) * i2 * c;
 if (N > BASE) {
  small_div({K(1)}, s, c, BASE, h);
  Spectrum<Conv, K> S, H, T;
  S.assign(s.data(), BASE, BASE);
  for (int m= BASE;; m*= 2) {
   const int m2= std::min(2 * m, N), l= 2 * m, c= m2 - m;
   const K* t= S.product_above(S, S, m, m2, [&](int i) { return u[i]; });
   for (int i= m; i < m2; ++i) s[i]= (u[i] - t[i - m]) * i2;
   if (m2 < N || !short_head(c, l)) H.assign(h.data(), m, l);
   t= head(T, s.data() + m, c, H, h.data(), l), std::copy(t, t + c, s.begin() + m);
   if (m2 == N) break;
   S.assign(s.data(), l, l), extend_inv(T, T.product(S, H, l, m, l), H, m, l, h);
  }
 }
 s.insert(s.begin(), half, K());
 return s;
}
}  // namespace fps
