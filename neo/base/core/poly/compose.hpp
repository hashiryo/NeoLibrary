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
// m が 128 以上なら、両端の段は 1 変数の短い変換で回す。変換の量が 2 割近く減る。
//   幅が m と m / 2 の段 (y の次数が 1 と 2)：行ごとに、x の長さ 2 h の変換 (rows_*)。
//   幅が 8、4、2 の段：x^k の係数を y の多項式とみて、列ごとに長さ 2 m / h の変換 (cols_*)。
// どちらも、分母の定数項 (行 0 と列 0) が 1 と分かっているので、その分の積は取らない。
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
// 幅 h の分母の係数 q (行の間隔 2 h) の行 1, ..., m / h を、長さ 2 h の変換に替える。幅 h / 2 の分母の係数を v に作る。w は h 個の作業場。
template <class Ntt, class K> void rows_denominator(K* q, K* v, K* w, int m, int h) {
 const int deg= m / h;
 std::fill(v, v + 4 * m, K()), v[0]= K(1);
 for (int r= 1; r <= deg; ++r) {
  for (int i= 0; i < h / 2; ++i) v[h * r + i]= q[2 * h * r + 2 * i] + q[2 * h * r + 2 * i];
  Ntt::forward(q + 2 * h * r, 2 * h, h);
 }
 for (int r= 2; r <= 2 * deg; ++r) {
  const int a= r / 2, b= r - a;
  NttGraeffe<Ntt>::template graeffe<0>(w, q + 2 * h * a, q + 2 * h * b, 2 * h), Ntt::inverse(w, h, h / 2);
  for (int i= 0; i < h / 2; ++i) v[h * r + i]+= a == b ? w[i] : w[i] + w[i];
 }
}
// x^k (1 <= k < h) の係数の、y の多項式。長さ 2 m / h の変換 1 つ分と、もう 1 項の広さがある。
template <class K> K* column(K* c, int m, int h, int k) { return c + std::size_t(2 * m / h + 16) * k; }
// 幅 h の分母の列 c を、符号 (-1)^k を掛けて変換し、d に置く。幅 h / 2 の分母の列を e に作る。w は作業場。
template <class Ntt, class K> void cols_denominator(const K* c, K* d, K* e, K* w, int m, int h) {
 const int len= 2 * m / h;
 for (int k= 1; k < h; ++k) {
  const K* a= column(c, m, h, k);
  K *b= column(d, m, h, k), *z= column(w, m, h, k);
  for (int i= 0; i < len; ++i) b[i]= k % 2 ? -a[i] : a[i];
  Ntt::forward(b, len);
  if (k % 2 && k < h - 2)
   for (int i= 0; i < len; ++i) z[i]= -b[i];
 }
 for (int j= 1; j < h / 2; ++j) {
  const K *x[8], *y[8], *a= column(c, m, h, 2 * j);
  for (int k= 1; k < 2 * j; ++k) x[k - 1]= column(k % 2 ? w : d, m, h, k), y[k - 1]= column(d, m, h, 2 * j - k);
  K* b= column(e, m, h / 2, j);
  Ntt::product_sum(b, x, y, 2 * j - 1, len);
  for (int i= 1; i <= len / 2; ++i) b[i]+= a[i] + a[i];
  b[len]= b[0], b[0]= K(), std::fill(b + len + 1, b + 2 * len, K());  // y^len の項が y^0 に巻き付いている
 }
}
// 段の置き方。2 変数のまま回す段の幅は、bottom より大きく top まで。
struct Ends {
 bool on;
 int top, bottom;
 explicit Ends(int m): on(m >= 128), top(on ? m / 4 : m), bottom(on ? 8 : 1) {}
};
// 幅 8 の段の係数 a (行の間隔 16) の、行 0, ..., rows - 1 を、列に分ける。長さ m / 4 までの残りは 0 にする。
template <class K> void split_columns(const K* a, K* c, int m, int rows) {
 for (int k= 0; k < 8; ++k) {
  K* b= column(c, m, 8, k);
  for (int i= 0; i < rows; ++i) b[i]= a[16 * i + k];
  std::fill(b + rows, b + m / 4, K());
 }
}
template <class Ntt, class K> std::vector<K> compose_ntt(const std::vector<K>& f, const std::vector<K>& g, int n, int t) {
 const int m= 1 << t, half= 2 * m, l= 4 * m, nf= std::min(n, int(f.size()));
 const Ends ends(m);
 Buf<K> qs(std::size_t(t) * l), work(2 * std::size_t(l + 256));
 K *u= work.data(), *r= u + l + 256;
 const auto q= [&](int h) { return qs.data() + std::size_t(l) * (t - __builtin_ctz(unsigned(h))); };  // 幅 h の段の分母
 first_denominator(q(m), g, n, l);
 int h= m;
 for (; h > ends.top; h/= 2) rows_denominator<Ntt>(q(h), q(h / 2), r, m, h);
 for (; h > ends.bottom; h/= 2)
  if (Ntt::forward(q(h), l, h); h > 2) next_denominator<Ntt>(q(h / 2), q(h), l, h);
 if (ends.on) {
  K *w= r + half + 128, *v= u + m + 128;
  split_columns(q(8), r, m, m / 8 + 1);
  for (; h > 1; h/= 2) cols_denominator<Ntt>(r, q(h), u, w, m, h), std::copy(u, u + half + 128, r);
  // P を x の多項式とみた係数の列。幅 h の段では h / 2 本あり、それぞれ y の 2 m / h 項。
  std::fill(u, u + m, K());
  for (int k= 0; k < nf; ++k) u[m - 1 - k]= f[k];
  for (h= 2; h <= 8; h*= 2) {
   const int len= 2 * m / h;
   for (int j= 0; j < h / 2; ++j) std::copy_n(column(u, m, h, j), len, column(r, m, h, j)), Ntt::forward(column(r, m, h, j), len);
   for (int c= 0; c < h; ++c) {
    const K *x[4], *y[4], *a= column(u, m, h, c / 2) + len / 2;
    K* b= column(v, m, 2 * h, c);
    int terms= 0;
    for (; 2 * terms < c; ++terms) x[terms]= column(r, m, h, terms), y[terms]= column(q(h), m, h, c - 2 * terms);
    if (terms) Ntt::product_sum(w, x, y, terms, len);
    for (int i= 0; i < len / 2; ++i) b[i]= (terms ? w[len / 2 + i] : K()) + (c % 2 ? K() : a[i]);
   }
   std::copy(v, v + m + 128, u);
  }
  std::fill(r, r + half, K());
  for (int k= 0; k < 8; ++k)
   for (int i= 0; i < m / 8; ++i) r[16 * i + k]= column(u, m, 16, k)[i];
  std::swap(u, r);
 } else {
  std::fill(u, u + half, K()), h= 2;
  for (int k= 0; k < nf; ++k) u[2 * (m - 1 - k)]= f[k];
 }
 for (; h <= ends.top; h*= 2) {
  Ntt::forward(u, half, h / 2), NttGraeffe<Ntt>::graeffe_up(r, u, q(h), l), Ntt::inverse(r, l, h);
  for (int i= 0; i < half; i+= 2 * h) std::copy_n(r + half + i, h, u + i), std::fill_n(u + i + h, h, K());
 }
 // 行 a (幅 h / 2、間隔 h) の P から、P(x^2, y) Q(-x, y) の行 deg, ..., 2 deg - 1 を作る。
 for (; h <= m; h*= 2) {
  const int deg= m / h;
  K *w= r + (2 * deg - 1) * h, *z= w + 2 * h;
  for (int a= 0; a < 2 * deg - 1; ++a) std::copy_n(u + h * a, h / 2, r + h * a), Ntt::forward(r + h * a, h, h / 2);
  for (int a= deg; a < 2 * deg; ++a) {
   for (int b= 1; b <= deg; ++b) {
    NttGraeffe<Ntt>::graeffe_up(b == 1 ? w : z, r + h * (a - b), q(h) + 2 * h * b, 2 * h);
    if (b > 1)
     for (int i= 0; i < 2 * h; ++i) w[i]+= z[i];
   }
   Ntt::inverse(w, 2 * h, h);
   for (int i= 0; i < h / 2; ++i) w[2 * i]+= u[h * a + i];
   std::copy_n(w, h, u + 2 * h * (a - deg));
  }
 }
 return std::vector<K>(u, u + n);
}
template <class Ntt, class K> std::vector<K> power_projection_ntt(const std::vector<K>& g, const std::vector<K>& w, int len, int t) {
 const int n= int(w.size()), m= 1 << t, half= 2 * m, l= 4 * m;
 const Ends ends(m);
 Buf<K> work((ends.on ? 5 : 2) * std::size_t(l + 256));
 K *p= work.data(), *q= p + l + 256;
 std::fill(p, p + l, K());
 for (int i= 0; i < n; ++i) p[m - 1 - i]= w[i];
 first_denominator(q, g, n, l);
 int h= m;
 K *r= q + l + 256, *u= r + l + 256, *v= u + l + 256;  // 両端の段だけで使う
 for (; h > ends.top; h/= 2) {
  const int deg= m / h;
  K *s= r + half, *z= s + h;
  rows_denominator<Ntt>(q, v, s, m, h);
  for (int a= 0; a < deg; ++a) std::copy_n(p + 2 * h * a, h, r + 2 * h * a), Ntt::forward(r + 2 * h * a, 2 * h, h);
  std::fill(u, u + l, K());
  for (int c= 0; c < 2 * deg; ++c) {
   int terms= 0;
   for (int b= std::max(1, c - deg + 1); b <= std::min(deg, c); ++b) {
    NttGraeffe<Ntt>::template graeffe<1>(terms ? z : s, r + 2 * h * (c - b), q + 2 * h * b, 2 * h);
    if (terms++)
     for (int i= 0; i < h; ++i) s[i]+= z[i];
   }
   if (terms) Ntt::inverse(s, h, h / 2), std::copy_n(s, h / 2, u + h * c);
   if (c < deg)
    for (int i= 0; i < h / 2; ++i) u[h * c + i]+= p[2 * h * c + 2 * i + 1];
  }
  std::swap(p, u), std::swap(q, v);
 }
 for (; h > ends.bottom; h/= 2) {
  Ntt::forward(p, l, h), Ntt::forward(q, l, h);
  NttGraeffe<Ntt>::template graeffe<1>(p, p, q, l), Ntt::inverse(p, half, h / 2);
  if (h == 2) break;
  next_denominator<Ntt>(q, q, l, h);
  for (int i= 0; i < half; i+= h) std::fill_n(p + i + h / 2, h / 2, K());
  std::fill(p + half, p + l, K());
 }
 std::vector<K> res(len);
 if (!ends.on) {
  for (int k= 0; k < len && k < m; ++k) res[k]= p[2 * k];
  return res;
 }
 split_columns(q, r, m, m / 8 + 1), split_columns(p, v, m, m / 8), std::copy(v, v + half + 128, p);
 for (; h > 1; h/= 2) {
  const int size= 2 * m / h;
  K* e= u + half + 128;
  cols_denominator<Ntt>(r, q, u, r + half + 128, m, h);
  for (int a= 0; a < h - 1; ++a) std::copy_n(column(p, m, h, a), size / 2, column(v, m, h, a)), Ntt::forward(column(v, m, h, a), size, size / 2);
  for (int j= 0; j < h / 2; ++j) {
   const K *x[8], *y[8], *a= column(p, m, h, 2 * j + 1);
   for (int b= 1; b <= 2 * j + 1; ++b) x[b - 1]= column(v, m, h, 2 * j + 1 - b), y[b - 1]= column(q, m, h, b);
   K* b= column(e, m, h / 2, j);
   Ntt::product_sum(b, x, y, 2 * j + 1, size);
   for (int i= 0; i < size / 2; ++i) b[i]+= a[i];
  }
  std::copy(u, u + half + 128, r), std::copy(e, e + half + 128, p);
 }
 std::copy_n(p, std::min(len, m), res.begin());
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
