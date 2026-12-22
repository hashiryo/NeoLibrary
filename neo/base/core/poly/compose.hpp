#pragma once
// 合成と、その転置 (power projection)。g の定数項は 0 であること。どちらも O(M(n) log n) (M は畳み込みの手間)。
//   compose(f, g, n): f(g(x)) = Σ_k f_k g(x)^k の先頭 n 項。
//   power_projection(g, w, len): Σ_i w_i [x^i] g(x)^k を、k = 0, ..., len - 1 について求める。
// 方法は Kinoshita–Li。power projection の答えは [x^{n-1}] P(x) / (1 - y g(x)) の y^k の係数で、P(x) = Σ_i w_i x^{n-1-i} とする。
// 分母 Q と分子 P に Q(-x, y) を掛けると、分母は x^2 の式になり、分子は次数の偶奇が n - 1 と同じ項だけが効く。
//   Q'(x^2, y) = Q(x, y) Q(-x, y)、x^par P'(x^2, y) = P(x, y) Q(-x, y) の偶奇が par の項
// と x の幅を半分にし、y の次数を倍にする段を、x の幅が 1 になるまで繰り返す。g(0) = 0 なので、残る分母は 1 になる。
// 合成は、この段を逆順に転置したもの。P を x と y の両方について逆順に持つと、段の転置は「x を x^2 に広げ、Q(-x, y) を掛け、y の上半分を取る」になる。
// 2 変数の多項式は、x の幅を h、y を上の桁として、添字 2 h y + x の 1 本の配列に並べる。幅の倍だけ空けるので、積の x が次の行にはみ出さない。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/ntt_graeffe.hpp"
#include "neo/base/core/util/alloc.hpp"

namespace compose_internal {
template <class K> using Buf= std::vector<K, alloc_internal::AllocNoInit<K>>;

// 核の変換で段を回す道。配列は長さ l = 4 m の 1 本で、m = 2^t は n 以上の 2 の冪 (変換が長さ 128 からなので、32 以上)。
// 分母は y の次数がいちばん上の行がちょうど l に届くので、積を取ると行 0 に巻き付く。行 0 のもとの値は 1 と分かっているので、引けば戻せる。
inline int size_log(int n) {
 int t= 5;
 while ((1 << t) < n) ++t;
 return t;
}
// Q = 1 - y g(x)。
template <class K> void first_denominator(K* q, const std::vector<K>& g, int n, int l) {
 std::fill(q, q + l, K()), q[0]= K(1);
 for (int i= 1; i < n && i < int(g.size()); ++i) q[l / 2 + i]= -g[i];
}
// 幅 h の分母の変換 q から、幅 h / 2 の分母の係数を v に作る。v は q と同じでもよい。
template <class Ntt, class K> void next_denominator(K* v, const K* q, int l, int h) {
 const int half= l / 2, w= h / 2;
 NttGraeffe<Ntt>::template graeffe<0>(v, q, q, l), Ntt::inverse(v, half, w);
 std::copy(v, v + w, v + half), std::fill(v + half + w, v + l, K()), v[half]-= K(1);
 std::fill(v, v + h, K()), v[0]= K(1);
 for (int i= h; i < half; i+= h) std::fill(v + i + w, v + i + h, K());
}
template <class Ntt, class K> std::vector<K> compose_ntt(const std::vector<K>& f, const std::vector<K>& g, int n, int t) {
 const int m= 1 << t, half= 2 * m, l= 4 * m;
 Buf<K> qs(std::size_t(t) * l), u(half), r(l);
 K* q= qs.data();
 first_denominator(q, g, n, l);
 for (int h= m; Ntt::forward(q, l, h), h > 2; h/= 2, q+= l) next_denominator<Ntt>(q + l, q, l, h);
 std::fill(u.begin(), u.end(), K());
 for (int k= 0; k < n && k < int(f.size()); ++k) u[2 * (m - 1 - k)]= f[k];
 for (int h= 2;; h*= 2, q-= l) {
  Ntt::forward(u.data(), half, h / 2), NttGraeffe<Ntt>::graeffe_up(r.data(), u.data(), q, l), Ntt::inverse(r.data(), l, h);
  if (h == m) return std::vector<K>(r.begin() + half, r.begin() + half + n);
  for (int i= 0; i < half; i+= 2 * h) std::copy_n(&r[half + i], h, &u[i]), std::fill_n(&u[i + h], h, K());
 }
}
template <class Ntt, class K> std::vector<K> power_projection_ntt(const std::vector<K>& g, const std::vector<K>& w, int len, int t) {
 const int n= int(w.size()), m= 1 << t, half= 2 * m, l= 4 * m;
 Buf<K> p(l), q(l);
 std::fill(p.begin(), p.end(), K());
 for (int i= 0; i < n; ++i) p[m - 1 - i]= w[i];
 first_denominator(q.data(), g, n, l);
 for (int h= m;; h/= 2) {
  Ntt::forward(p.data(), l, h), Ntt::forward(q.data(), l, h);
  NttGraeffe<Ntt>::template graeffe<1>(p.data(), p.data(), q.data(), l), Ntt::inverse(p.data(), half, h / 2);
  if (h == 2) break;
  next_denominator<Ntt>(q.data(), q.data(), l, h);
  for (int i= 0; i < half; i+= h) std::fill_n(&p[i + h / 2], h / 2, K());
  std::fill(p.begin() + half, p.end(), K());
 }
 std::vector<K> res(len);
 for (int k= 0; k < len && k < m; ++k) res[k]= p[2 * k];
 return res;
}

// 畳み込みの口だけで段を回す道。分母は定数項が 1 なので 1 + y r(x, y) と書き、r だけを持つ。
// x の幅は h -> (h + 1) / 2 と縮め、段ごとに並べ直す。最後の行の余りは持たないので、どの積も長さ 4 n (n が 2 の冪なら) の変換に収まる。
template <class K> std::vector<K> flip(std::vector<K> a) {
 for (std::size_t i= 1; i < a.size(); i+= 2) a[i]= -a[i];
 return a;
}
// k a(x, y) + y a(x, y) r(-x, y) のうち、x の次数の偶奇が par の項。幅 h の並びから幅 (h + 1) / 2 の並びにし、y は rows 行だけ残す。
template <class Conv, class K> std::vector<K> halve(const std::vector<K>& a, const std::vector<K>& r, K k, int par, int h, int rows) {
 const std::vector<K> c= convolve<Conv>(a, flip(r));
 const int w= (h + 1) / 2;
 std::vector<K> res((2 * std::size_t(rows) - 1) * w);
 for (std::size_t y= 0; y < std::size_t(rows); ++y)
  for (int x= 0; x < w; ++x) {
   const std::size_t i= y * 2 * h + 2 * x + par, j= i - 2 * h;
   if (i < a.size()) res[y * 2 * w + x]= a[i] * k;
   if (y > 0 && j < c.size()) res[y * 2 * w + x]+= c[j];
  }
 return res;
}
template <class K> std::vector<K> first_tail(const std::vector<K>& g, int n) {
 std::vector<K> r(n);
 for (int i= 1; i < n && i < int(g.size()); ++i) r[i]= -g[i];
 return r;
}
template <class Conv, class K> std::vector<K> compose_range(const std::vector<K>& f, const std::vector<K>& g, int n) {
 std::vector<int> hs{n};
 while (hs.back() > 1) hs.push_back((hs.back() + 1) / 2);
 const int t= int(hs.size()) - 1;
 std::vector<std::vector<K>> rs{first_tail(g, n)};
 for (int s= 0; s + 1 < t; ++s) rs.push_back(halve<Conv>(rs[s], rs[s], K(2), 0, hs[s], 2 << s));
 std::vector<K> u((std::size_t(2) << t) - 1);
 for (int k= 0; k < n && k < int(f.size()); ++k) u[2 * ((std::size_t(1) << t) - 1 - k)]= f[k];
 for (int s= t; s--;) {
  const int h= hs[s], w= hs[s + 1], rows= 1 << s, up= rows * 2 * h;
  std::vector<K> e((4 * std::size_t(rows) - 1) * h);  // u(x^2, y)
  for (int y= 0; y < 2 * rows; ++y)
   for (int x= 0; x < w; ++x) e[std::size_t(y) * 2 * h + 2 * x]= u[std::size_t(y) * 2 * w + x];
  u= convolve_range<Conv>(e, flip(rs[s]), up - 2 * h, up - 2 * h + (2 * rows - 1) * h);
  for (std::size_t i= 0; i < u.size(); ++i) u[i]= i / h & 1 ? K() : u[i] + e[up + i];
 }
 return u;
}
template <class Conv, class K> std::vector<K> power_projection_range(const std::vector<K>& g, const std::vector<K>& w, int len) {
 const int n= int(w.size());
 std::vector<K> p(w.rbegin(), w.rend()), r= first_tail(g, n), res(len);
 for (int h= n, rows= 1; h > 1; h= (h + 1) / 2) {
  rows= std::min(2 * rows, len);
  p= halve<Conv>(p, r, K(1), (h - 1) & 1, h, rows);
  if (h > 2) r= halve<Conv>(r, r, K(2), 0, h, rows);
 }
 for (int k= 0; k < len && 2 * std::size_t(k) < p.size(); ++k) res[k]= p[2 * std::size_t(k)];
 return res;
}
}  // namespace compose_internal

// f(g) mod x^n の n 項。g[0] = 0。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> compose(const std::vector<K>& f, const std::vector<K>& g, int n) {
 assert(g.empty() || g[0] == K());
 if (n <= 0) return {};
 using Ntt= kernel_t<Conv, K>;
 if constexpr (convolve_internal::has_transform<Ntt, K>)
  if (const int t= compose_internal::size_log(n); (K::mod() - 1) % (4u << t) == 0) return compose_internal::compose_ntt<Ntt>(f, g, n, t);
 return compose_internal::compose_range<Conv>(f, g, n);
}
// Σ_i w[i] [x^i] g(x)^k (0 <= k < len)。g[0] = 0。g の |w| 次以上は使わない。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> power_projection(const std::vector<K>& g, const std::vector<K>& w, int len) {
 assert(g.empty() || g[0] == K());
 if (len <= 0 || w.empty()) return std::vector<K>(std::max(len, 0));
 using Ntt= kernel_t<Conv, K>;
 if constexpr (convolve_internal::has_transform<Ntt, K>)
  if (const int t= compose_internal::size_log(int(w.size())); (K::mod() - 1) % (4u << t) == 0) return compose_internal::power_projection_ntt<Ntt>(g, w, len, t);
 return compose_internal::power_projection_range<Conv>(g, w, len);
}
