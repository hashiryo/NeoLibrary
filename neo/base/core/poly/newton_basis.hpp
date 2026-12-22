#pragma once
// 単項式の基底と Newton 基底の行き来。
//   monomial_to_newton: f(X) = Σ a_i X^i = Σ b_i Π_{j<i} (X - p_j) となる b を返す。
//   newton_to_monomial: その逆向きで、b から f の単項式の係数を返す。
// どちらも O(M(n) log n)。n は 2 の冪に切り上げて、余りの葉は X で埋める (答えの先頭 n 個だけを読む)。
// 核はテンプレート引数 Conv で受け、畳み込みの共通の口と fps::div に渡す。K は体で、点は何でもよい。
//
// monomial_to_newton は、Newton 基底から monomial 基底への写像 T: b -> f が下三角 (Q_i = Π_{j<i}(X - p_j) の
// X^i の係数が 1) なので、その転置を降ろして T^{-1} f を作る。根の多項式 P = Π (X - p_j) の反転の逆数を
// 1 回だけ取り、部分積木を上から下りながら、右の子の多項式を掛けて高い側の半分を左の子へ、残りを右の子へ渡す。
// 部分積木は平らな配列に段ごとに並べ、8 点以下の段は点から Horner の形で直接作る。
// 降下も 8 点以下の区間は畳み込みを呼ばずに直接降ろす (節ごとに vector を確保しない)。
// newton_to_monomial は逆向きの分割統治で、区間の後半の多項式に前半の部分積木を掛けて足す。
// 出典: monomial_to_newton の形は Library Checker の conversion_from_monomial_basis_to_newton_basis の
// correct.cpp (2026-11-29 に参照)。
#include <algorithm>
#include <cassert>
#include <utility>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/spectrum.hpp"
#include "neo/base/core/poly/fps.hpp"

namespace newton_basis_internal {
// 区間を直接作る (畳み込みを呼ばない) 上限の点数。
inline constexpr int NEWTON_PART_NAIVE= 8;

// 点 p[l..l+len) の部分積 (X - p_l) ... (X - p_{l+len-1}) を昇冪で q に書く。len <= NEWTON_PART_NAIVE。
// 掛けるたびに次数を 1 伸ばし、Horner の形で 1 本の配列を書き換える。
template <class K> void newton_product_direct(const std::vector<K>& p, int n, int l, int len, K* q) {
 q[0]= K(1);
 for (int i= 0; i < len; ++i) {
  const K pk= l + i < n ? p[l + i] : K();
  q[i + 1]= q[i];
  for (int j= i; j > 0; --j) q[j]= q[j - 1] - q[j] * pk;
  q[0]= -q[0] * pk;
 }
}

// 区間 [l, r) の (Π_{j<r} (X - p_j)、Σ_{k<r} b_k Π_{j<k} (X - p_j)) を返す (j は l から)。
// 区間の前半と後半に分け、後半の多項式に前半の部分積木を掛けて足す。
// 小さい区間は Horner の形で直接作り、長さ 1 の多項式を大量に作らない。
template <class Conv, class K>
std::pair<std::vector<K>, std::vector<K>> newton_part(const std::vector<K>& b, const std::vector<K>& p, int l, int r) {
 const int n= int(b.size());
 if (r - l <= NEWTON_PART_NAIVE) {
  // q = Π (X - p_k)、f = Σ b_k Π_{j<k} (X - p_j) を、Horner の形で直接作る。
  // q も f も 1 本の配列を昇冪で持ち、掛けた次数だけ伸ばす。
  const int len= r - l;
  std::vector<K> q(len + 1, K()), f(len, K());
  newton_product_direct<K>(p, n, l, len, q.data());
  f[0]= r - 1 < n ? b[r - 1] : K();
  for (int i= len - 2, e= 0; i >= 0; --i, ++e) {  // f <- f (X - p_k) + b_k
   const K pk= l + i < n ? p[l + i] : K(), bk= l + i < n ? b[l + i] : K();
   f[e + 1]= f[e];
   for (int j= e; j > 0; --j) f[j]= f[j - 1] - f[j] * pk;
   f[0]= bk - f[0] * pk;
  }
  return {std::move(q), std::move(f)};
 }
 const int mid= (l + r) >> 1;
 auto [ql, fl]= newton_part<Conv, K>(b, p, l, mid);
 auto [qr, fr]= newton_part<Conv, K>(b, p, mid, r);
 std::vector<K> q= convolve<Conv>(ql, qr);
 std::vector<K> t= convolve<Conv>(ql, fr);
 std::vector<K> f= std::move(fl);
 f.resize(t.size(), K());
 for (int i= 0; i < int(t.size()); ++i) f[i]+= t[i];
 return {std::move(q), std::move(f)};
}

// 平らな配列の部分積木の、段 d の先頭の添字。段 d は大きさ s >> d の節 2^d 本で、
// 節 1 本は次数 s >> d の多項式 (係数が 1 本多い) を持つ。段 0 が根。
inline int level_offset(int s, int d) { return d * s + (1 << d) - 1; }

// 大きさ len (<= NEWTON_PART_NAIVE) の区間のブロック h から、その区間の b を直接作る。
// 転置の降下を畳み込みなしで行う。区間を半分に分け、右の半分の点の部分積を掛けた高い側の半分を
// 左の子に、ブロックの高い側の半分をそのまま右の子に渡す、を葉まで繰り返す。
template <class K> void newton_descend_direct(K* h, const std::vector<K>& p, int n, int seg, int len) {
 K q[NEWTON_PART_NAIVE + 1], t[NEWTON_PART_NAIVE];
 for (int cap= len; cap > 1; cap>>= 1) {
  const int half= cap>> 1;
  for (int l0= 0; l0 < len; l0+= cap) {
   newton_product_direct<K>(p, n, seg + l0 + half, half, q);  // 右の子の部分積
   for (int k= 0; k < half; ++k) {  // 左の子 = (h q) の [half, cap)
    K sum= K();
    for (int i= k; i <= half + k; ++i) sum+= h[l0 + i] * q[half + k - i];
    t[k]= sum;
   }
   for (int k= 0; k < half; ++k) h[l0 + k]= t[k];
  }
 }
}
}  // namespace newton_basis_internal

// a の多項式を、点 p の Newton 基底 (Π_{j<i}(X - p_j)) の係数に直す。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> monomial_to_newton(const std::vector<K>& a, const std::vector<K>& p) {
 using newton_basis_internal::level_offset;
 using newton_basis_internal::NEWTON_PART_NAIVE;
 using newton_basis_internal::newton_descend_direct;
 using newton_basis_internal::newton_product_direct;
 const int n= int(a.size());
 assert(int(p.size()) == n);
 std::vector<K> res(n, K());
 if (n == 0) return res;
 int s= 1;
 while (s < n) s<<= 1;
 // 部分積木 (昇冪) を平らな配列 tr に段ごとに並べる。段 d の節 o (2^d <= o < 2^(d+1)) の多項式は
 // tr[level_offset(s, d) + (o - 2^d) * (cap + 1)] から cap + 1 項 (cap = s >> d)。
 // 一番下の段の cap は 8 (s < 8 のときは根だけ)。それより下は降りるときに直接作る。
 int D= 0;
 while ((s>> (D + 1)) >= NEWTON_PART_NAIVE) ++D;
 std::vector<K> tr(std::size_t(D + 1) * s + (2 << D) - 1);
 {
  const int cap= s>> D, base= level_offset(s, D), nodes= 1 << D;
  for (int o= nodes; o < 2 * nodes; ++o)
   newton_product_direct<K>(p, n, (o - nodes) * cap, cap, tr.data() + base + (o - nodes) * (cap + 1));
 }
 // 上の段の節は、子の積 (cap + 1 項、最高次は 1) を長さ cap の巡回の積で作る。最高次の 1 は x^0 に折り返すので、
 // [1, cap) だけを積から取り、x^0 は子の定数項の積、x^cap は 1 と置く。右の子の変換は、降りる段の積でも使う。
 std::vector<Spectrum<Conv, K>> right(std::size_t(1) << D);
 Spectrum<Conv, K> L, T;
 for (int d= D - 1; d >= 0; --d) {
  const int cap= s>> d, half= cap>> 1, base= level_offset(s, d), cbase= level_offset(s, d + 1), nodes= 1 << d;
  for (int o= nodes; o < 2 * nodes; ++o) {
   const K *lc= tr.data() + cbase + (2 * o - 2 * nodes) * (half + 1), *rc= lc + half + 1;
   K* out= tr.data() + base + (o - nodes) * (cap + 1);
   L.assign(lc, half + 1, cap), right[o].assign(rc, half + 1, cap);
   const K* c= T.product(L, right[o], cap, 1, cap);
   out[0]= lc[0] * rc[0], std::copy(c, c + (cap - 1), out + 1), out[cap]= K(1);
  }
 }
 // 根の多項式の反転で、f の反転を割る。g = rev(rev(f) / rev(P))。
 std::vector<K> f(s, K()), pr(s + 1);
 for (int i= 0; i < n; ++i) f[s - 1 - i]= a[i];
 std::reverse_copy(tr.begin(), tr.begin() + s + 1, pr.begin());
 std::vector<K> g= fps::div<Conv>(f, pr, s);
 std::reverse(g.begin(), g.end());
 // 転置の降下。段 d の節 o のブロックは g[(o - 2^d) * cap] から cap 項で、子のブロックが同じ場所に入る。
 // 左の子へは h と右の子の積の [half, cap) を渡す。長さ cap の巡回の積で、折り返しは [0, half) にしか来ない。
 for (int d= 0; d < D; ++d) {
  const int cap= s>> d, half= cap>> 1, nodes= 1 << d;
  for (int o= nodes; o < 2 * nodes; ++o) {
   K* h= g.data() + (o - nodes) * cap;
   const K* t= T.times(h, cap, right[o], cap, half, cap);
   std::copy(t, t + half, h);
  }
 }
 // 残りの 8 点以下の区間は直接降ろす。
 {
  const int len= s>> D, nodes= 1 << D;
  K h[NEWTON_PART_NAIVE];
  for (int o= nodes; o < 2 * nodes; ++o) {
   const int seg= (o - nodes) * len;
   std::copy(g.begin() + seg, g.begin() + seg + len, h);
   newton_descend_direct<K>(h, p, n, seg, len);
   for (int j= 0; j < len && seg + j < n; ++j) res[seg + j]= h[j];
  }
 }
 return res;
}

// b が f = Σ b_i Π_{j<i} (X - p_j) の係数であるとき、f の単項式の係数を返す。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> newton_to_monomial(const std::vector<K>& b, const std::vector<K>& p) {
 const int n= int(b.size());
 assert(int(p.size()) == n);
 if (n == 0) return {};
 int s= 1;
 while (s < n) s<<= 1;
 std::vector<K> res= newton_basis_internal::newton_part<Conv, K>(b, p, 0, s).second;
 res.resize(n);
 return res;
}
