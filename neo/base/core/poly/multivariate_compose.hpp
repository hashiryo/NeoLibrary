#pragma once
// 多変数の多項式への合成。
//   multivariate_compose(dim, f, g): f(g(x_1, ..., x_k)) のうち、各変数 x_j の次数が dim[j] 未満の項を返す。
// g は N = Π dim[j] 個の係数で、添字は Σ_j e_j Π_{i<j} dim[i] (x_1 が下の桁。multivariate_convolve と同じ)。定数項は何でもよい。
// f は 1 変数の多項式の係数の列で、長さは何でもよい (法より短いこと)。返り値は N 個。
// 方法は zhoukangyang の記事 (https://www.cnblogs.com/zkyJuruo/p/18809573 の 2025-04-15 の追記) による。
// g0 を g の x_1 = 0 の部分とすると、g - g0 は x_1 で割り切れるので、
//   f(g) = Σ_{m < dim[0]} f^(m)(g0) / m! (g - g0)^m
// になる。右辺は x_1 だけの合成で、係数の f^(m)(g0) / m! は変数が 1 つ少ない同じ問題なので、変数を 1 つずつ消せる。
// 要る微分の本数は、残りの変数の Σ (dim[j] - 1) + 1 本で済む。全体は O(N log^2 N) で、変数の数も係数に掛かる。
// 変数は大きさの小さい順に外側に置く (大きい変数を内側で処理すると、合成の本数と大きさの積が小さい)。
// 各段の合成は、係数の環 R (消し終えていない内側の変数の多項式) を係数にした、x の 1 変数の合成で、次のように選び分ける。
//   いちばん内側 (R が定数): compose.hpp の compose。
//   大きさ 2: 掛け算 1 回 (集合冪級数への合成と同じ)。
//   大きさが小さい: Horner 法。
//   大きい: compose.hpp の compose_range と同じ段を、係数を R の要素 (連続した区画) にして回す Kinoshita–Li。
// 掛け算は multivariate_convolve と、その graded の道と同じ作りの mul_range なので、K は法がコンパイル時に決まった
// ntt_friendly な ZMod だけ。変換の長さは 8 N 以下なので、法が 998244353 なら N は 2^20 までが目安。
// 核 Conv を省くと K の既定の核を使う。核は使う側が include する (neo/base/core/convolve/ntt.hpp など)。
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/core/convolve/multivariate.hpp"
#include "neo/base/core/poly/compose.hpp"
#include "neo/base/core/poly/taylor_shift.hpp"
#include "neo/base/core/util/running_product.hpp"

namespace multivariate_compose_internal {
// これ以下の大きさの変数は Horner 法で回す (大きい所では Kinoshita–Li が速い)。
inline constexpr int kHorner= 40;
// R = F_p[y] / (y_j^{rd[j]}) (要素は S 個) の要素を係数にした x の多項式 (区画が x の次数の順に並ぶ) の積の、x の次数が
// [lo, hi) の区画。multivariate_convolve の graded の道と同じく、次数 chi ごとの重みを掛けた 1 変数の畳み込みを m 回足す。
// 1 変数の畳み込みは必要な範囲だけを取るので、全体の積を切り詰めるより変換の長さが半分で済む。
template <class Ntt, class K>
std::vector<K> mul_range(std::vector<int> rd, std::size_t S, const std::vector<K>& a, const std::vector<K>& b, std::size_t lo, std::size_t hi) {
 constexpr unsigned P= ntt_internal::static_ntt_mod<K>::mod;
 using Row= multivariate_internal::Rows<P>;
 const std::size_t na= std::min(a.size(), S * hi), nb= std::min(b.size(), S * hi), n= S * (hi - lo);
 rd.push_back(int(hi));
 multivariate_internal::Grades<P> grade(rd, int(S * hi));
 std::vector<K> c(n);
 multivariate_internal::Buf<K> work(na + nb + n);
 K *wa= work.data(), *wb= wa + na, *h= wb + nb;
 for (int s= 0; s < grade.m; ++s) {
  grade.set(s, K(1));
  if (s) Row::template mul<false>(wa, a.data(), grade.weight.data(), int(na)), Row::template mul<false>(wb, b.data(), grade.weight.data(), int(nb));
  Ntt::template convolve_range<K>(s ? wa : a.data(), int(na), s ? wb : b.data(), int(nb), int(S * lo), int(S * hi), h);
  Row::template mul<true>(c.data(), h, grade.inverse.data() + S * lo, int(n));
 }
 return c;
}
// 区画の番号 (x の次数と同じ偶奇) が奇数の区画の符号を反転する。a(-x, y)。
template <class K> std::vector<K> flip(std::vector<K> a, std::size_t S) {
 for (std::size_t i= S; i < a.size(); i+= 2 * S)
  for (std::size_t j= i; j < i + S; ++j) a[j]= -a[j];
 return a;
}
// f(g) の x の n 次未満。f と g は n 区画で、g の x^0 の区画は 0。段の組み方は compose.hpp の compose_range と同じ
// (2 変数の添字 z = 2 h y + x の区画を並べる)。
template <class Ntt, class K> std::vector<K> kinoshita_li(const std::vector<int>& rd, std::size_t S, const std::vector<K>& f, const std::vector<K>& g, int n) {
 std::vector<int> hs{n};
 while (hs.back() > 1) hs.push_back((hs.back() + 1) / 2);
 const int t= int(hs.size()) - 1;
 // 段 s の分母は Q = 1 + y r(x, y) で、r は y の行が 2^s 本 (行の間隔は 2 hs[s] 区画)。
 std::vector<std::vector<K>> rs(1, std::vector<K>(S * n));
 for (std::size_t i= S; i < S * std::size_t(n); ++i) rs[0][i]= -g[i];
 for (int s= 0; s + 1 < t; ++s) {
  // r'(x^2, y) = (2 r(x, y) + y r(x, y) r(-x, y)) の x の偶数次
  const std::vector<K>& r= rs[s];
  const std::size_t h= hs[s], w= hs[s + 1], rows= std::size_t(2) << s;
  const std::size_t len= (rows - 2) * 2 * h + 2 * w - 1;
  const std::vector<K> c= mul_range<Ntt>(rd, S, r, flip(r, S), 0, len);
  std::vector<K> next(S * (2 * rows - 1) * w);
  for (std::size_t y= 0; y < rows; ++y)
   for (std::size_t x= 0; x < w; ++x) {
    const std::size_t i= y * 2 * h + 2 * x;
    K* const to= next.data() + S * (y * 2 * w + x);
    if (S * i < r.size())
     for (std::size_t j= 0; j < S; ++j) to[j]= r[S * i + j] + r[S * i + j];
    if (y > 0)
     for (std::size_t j= 0; j < S; ++j) to[j]+= c[S * (i - 2 * h) + j];
   }
  rs.push_back(std::move(next));
 }
 // いちばん下の段では x の幅が 1 で、分母は 1。分子は y の次数を逆順に持つ。
 std::vector<K> u(S * ((std::size_t(2) << t) - 1));
 for (int k= 0; k < n; ++k) std::copy(f.begin() + S * k, f.begin() + S * (k + 1), u.begin() + S * 2 * ((std::size_t(1) << t) - 1 - k));
 for (int s= t; s--;) {
  const std::size_t h= hs[s], w= hs[s + 1], rows= std::size_t(1) << s, up= rows * 2 * h;
  std::vector<K> e(S * (4 * rows - 1) * h);  // u(x^2, y)
  for (std::size_t y= 0; y < 2 * rows; ++y)
   for (std::size_t x= 0; x < w; ++x) std::copy_n(u.begin() + S * (y * 2 * w + x), S, e.begin() + S * (y * 2 * h + 2 * x));
  const std::size_t lo= up - 2 * h, len= (2 * rows - 1) * h;
  const std::vector<K> c= mul_range<Ntt>(rd, S, e, flip(std::move(rs[s]), S), lo, lo + len);
  u.assign(S * len, K());
  for (std::size_t i= 0; i < len; ++i)
   if (!(i / h & 1))
    for (std::size_t j= 0; j < S; ++j) u[S * i + j]= c[S * i + j] + e[S * (up + i) + j];
 }
 return u;
}
// f(g) の x の n 次未満を Horner 法で。並びは kinoshita_li と同じ。g は x で割り切れるので、a_m を足した所の値は、このあと
// g を m 回掛けるので x の n - m 次未満だけ持てば足りる。掛け算の大きさは平均で半分になる。
template <class Ntt, class K> std::vector<K> horner(const std::vector<int>& rd, std::size_t S, const std::vector<K>& f, const std::vector<K>& g, int n) {
 std::vector<K> res(f.begin() + S * (n - 1), f.end());
 for (int m= n - 1; m--;) {
  res= mul_range<Ntt>(rd, S, res, g, 0, n - m);
  for (std::size_t h= 0; h < S; ++h) res[h]+= f[S * m + h];
 }
 return res;
}
// a_m (m < n、それぞれ R の要素) を係数にして Σ_m a_m g^m の x の n 次未満を返す。g と返り値は x が下の桁の並び (添字 x + n h)。
// g の x^0 の部分は 0。
template <class Conv, class K> std::vector<K> compose_one(const std::vector<int>& rd, std::size_t S, const std::vector<const std::vector<K>*>& a, const std::vector<K>& g) {
 using Ntt= kernel_t<Conv, K>;
 const int n= int(a.size());
 std::vector<K> res(S * n);
 if (S == 1) {
  std::vector<K> f(n);
  for (int m= 0; m < n; ++m) f[m]= (*a[m])[0];
  return compose<Conv>(f, g, n);
 }
 if (n == 2) {
  std::vector<K> g1(S);
  for (std::size_t h= 0; h < S; ++h) g1[h]= g[1 + 2 * h];
  const std::vector<K> c= multivariate_convolve<Ntt>(rd, *a[1], g1);
  for (std::size_t h= 0; h < S; ++h) res[2 * h]= (*a[0])[h], res[1 + 2 * h]= c[h];
  return res;
 }
 // x を上の桁にした並び (添字 h + S x) に直して回し、戻す
 std::vector<K> f(S * n), gr(S * n);
 for (int m= 0; m < n; ++m) std::copy(a[m]->begin(), a[m]->end(), f.begin() + S * m);
 for (std::size_t h= 0; h < S; ++h)
  for (int x= 0; x < n; ++x) gr[h + S * x]= g[x + n * h];
 const std::vector<K> u= n <= kHorner ? horner<Ntt>(rd, S, f, gr, n) : kinoshita_li<Ntt>(rd, S, f, gr, n);
 for (std::size_t h= 0; h < S; ++h)
  for (int x= 0; x < n; ++x) res[x + n * h]= u[h + S * x];
 return res;
}
}  // namespace multivariate_compose_internal

template <class Conv= convolve_internal::Auto, class K>
std::vector<K> multivariate_compose(const std::vector<int>& dim, const std::vector<K>& f, std::vector<K> g) {
 std::size_t N= 1, D= 0;  // D = Σ (dim - 1)
 for (int d: dim) {
  assert(d >= 1);
  N*= std::size_t(d), D+= d - 1;
 }
 assert(g.size() == N);
 assert(D < K::mod() && f.size() < K::mod());
 // 定数項 c を f に移す: f(g) = F(g - c)。g - c は D + 1 乗で 0 になるので、F は D + 1 項だけ要る。
 const K c= g[0];
 g[0]= K();
 std::vector<K> F= taylor_shift<Conv>(f, c);
 F.resize(D + 1);
 // 大きさ 1 の変数を外し、大きさの小さい順に並べ替える (添字の対応を perm に作る)
 std::vector<int> order;
 for (int j= 0; j < int(dim.size()); ++j)
  if (dim[j] > 1) order.push_back(j);
 std::stable_sort(order.begin(), order.end(), [&](int i, int j) { return dim[i] < dim[j]; });
 const int k= int(order.size());
 if (k == 0) return {F[0]};
 std::vector<int> nd(k);
 std::vector<std::size_t> weight(dim.size(), 0);
 for (std::size_t i= 0, p= 1; i < std::size_t(k); ++i) nd[i]= dim[order[i]], weight[order[i]]= p, p*= nd[i];
 std::vector<std::size_t> perm(N);
 {
  std::vector<int> digit(dim.size(), 0);
  std::size_t to= 0;
  for (std::size_t i= 0; i < N; ++i) {
   perm[i]= to;
   for (std::size_t j= 0; j < dim.size(); ++j) {
    if (++digit[j] < dim[j]) {
     to+= weight[j];
     break;
    }
    digit[j]= 0, to-= weight[j] * (dim[j] - 1);
   }
  }
 }
 std::vector<K> gp(N);
 for (std::size_t i= 0; i < N; ++i) gp[perm[i]]= g[i];
 std::vector<K> fact(D + 1), ifact(D + 1);
 running_product_internal::factorials(fact.data(), ifact.data(), int(D + 1));
 // dp[u] = F^(u)(g の、消していない外側の変数を 0 にしたもの)。内側の変数から戻していく。
 std::vector<std::vector<K>> dp(D + 1);
 for (std::size_t u= 0; u <= D; ++u) dp[u]= {F[u] * fact[u]};
 std::size_t P= N, U= D;
 for (int i= k; i--;) {
  const int n= nd[i];
  P/= n, U-= n - 1;  // P = Π_{j<i} nd[j]、U = Σ_{j<i} (nd[j] - 1)
  const std::size_t S= N / (P * n);
  const std::vector<int> rd(nd.begin() + i + 1, nd.end());
  std::vector<K> gi(S * n);
  for (std::size_t h= 0; h < S; ++h)
   for (int x= 1; x < n; ++x) gi[x + n * h]= gp[P * (x + n * h)];
  std::vector<std::vector<K>> next(U + 1);
  std::vector<std::vector<K>> a(n, std::vector<K>(S));
  std::vector<const std::vector<K>*> ap(n);
  for (std::size_t u= 0; u <= U; ++u) {
   for (int m= 0; m < n; ++m) {
    for (std::size_t h= 0; h < S; ++h) a[m][h]= dp[u + m][h] * ifact[m];
    ap[m]= &a[m];
   }
   next[u]= multivariate_compose_internal::compose_one<Conv>(rd, S, ap, gi);
  }
  dp= std::move(next);
 }
 std::vector<K> res(N);
 for (std::size_t i= 0; i < N; ++i) res[i]= dp[0][perm[i]];
 return res;
}
