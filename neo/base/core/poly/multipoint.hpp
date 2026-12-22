#pragma once
// 多点評価と補間。どちらも部分積木 (葉が X - x_i) の上で、転置の形で計算する。
// 木の多項式は反転して持つ (P* = X^deg P(1/X)、定数項が 1)。
// 多点評価は、根で S = f mod P を作り、v = rev(S) / P* を 1 回だけ求めてから、各節のブロックを
//   左の子 = (v * P_R*)[deg P_R, deg P)、右の子 = (v * P_L*)[deg P_L, deg P)
// で子へ降りる。葉のブロックが f(x_i)。割り算は根の 1 回だけで、あとは範囲の積だけ。
// 補間は、P' を同じ降下で評価して w_i = y_i / P'(x_i) を作り、下から
//   G = G_L * P_R* + G_R * P_L*
// でまとめる (反転したまままとまるので、最後に 1 回反転する)。
// 子の次数の和 ds が SMALL 以上の節では、木を作るときに子の多項式を、ds 以上の 2 冪の長さ L で変換し (spectrum.hpp)、降りる段とまとめる段でも使い回す。
// 子の積は ds + 1 項なので、長さ L が ds ちょうどなら最高次の項が x^0 に折り返す。x^0 の係数は 1、最高次の係数は子の最高次の係数の積と分かっているので、[1, ds) だけを積から取る。
// 降りる段とまとめる段の積は、長さ L で折り返しても、要る窓に重ならない。
// ds が SMALL 未満の節は、子の最高次の 1 を外して範囲の積で掛ける (親の反転は 1 + (u + w + u w) なので、積 u w は ds - 1 項)。
// 点の無い葉は多項式 1 にして積で消す (X にすると x_i = 0 の点と根が重なる)。
// 核はテンプレート引数 Conv で受ける。K は体で、点は相異なること。
// 小さい n では lagrange::interpolate (O(n^2)) の方が速いことがある。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/spectrum.hpp"
#include "neo/base/core/poly/fps.hpp"
#include "neo/base/core/poly/poly_divmod_fast.hpp"

namespace multipoint_internal {
template <class K> int deg(const std::vector<K>& p) { return p.empty() ? 0 : int(p.size()) - 1; }
constexpr int SMALL= 32;
inline int cyclic(int ds) {
 int l= 16;
 while (l < ds) l*= 2;
 return l;
}
// 部分積木。tr[sz + i] が葉、tr[1] が根で、点の無い葉は空 (多項式 1)。
// sp[c] は節 c の多項式の、親の長さ L の変換 (親の ds が SMALL 以上のときだけ作る)。
template <class Conv, class K> struct Tree {
 int sz= 1;
 std::vector<std::vector<K>> tr;
 std::vector<Spectrum<Conv, K>> sp;
 explicit Tree(const std::vector<K>& x) {
  const int m= int(x.size());
  while (sz < m) sz<<= 1;
  tr.resize(2 * sz), sp.resize(2 * sz);
  for (int i= 0; i < m; ++i) tr[sz + i]= {K(1), -x[i]};
  std::vector<K> t(SMALL);
  Spectrum<Conv, K> T;
  for (int i= sz - 1; i >= 1; --i) {
   const int dl= deg(tr[2 * i]), dr= deg(tr[2 * i + 1]), ds= dl + dr;
   if (dl == 0 || dr == 0) {  // 片方が 1 なら、もう片方と同じ
    if (ds > 0) tr[i]= tr[dl > 0 ? 2 * i : 2 * i + 1];
    continue;
   }
   tr[i].assign(ds + 1, K());
   tr[i][0]= K(1);
   if (ds >= SMALL) {
    const int l= cyclic(ds);
    sp[2 * i].assign(tr[2 * i].data(), dl + 1, l), sp[2 * i + 1].assign(tr[2 * i + 1].data(), dr + 1, l);
    const K* c= T.product(sp[2 * i], sp[2 * i + 1], l, 1, ds);
    std::copy(c, c + (ds - 1), tr[i].begin() + 1);
    tr[i][ds]= tr[2 * i][dl] * tr[2 * i + 1][dr];
   } else {
    const K *u= tr[2 * i].data() + 1, *w= tr[2 * i + 1].data() + 1;
    for (int j= 0; j < dl; ++j) tr[i][1 + j]+= u[j];
    for (int j= 0; j < dr; ++j) tr[i][1 + j]+= w[j];
    convolve_range<Conv>(u, dl, w, dr, 0, ds - 1, t.data());
    for (int j= 0; j < ds - 1; ++j) tr[i][2 + j]+= t[j];
   }
  }
 }
 // 各節のブロックを子へ降ろす。節 o のブロックは v[start, start + deg(o)) にあり、子のブロックも同じ場所に入る。
 // 点は前詰めなので、点の無い部分木のブロックは作らない。
 void descend(int m, std::vector<K>& v) const {
  Spectrum<Conv, K> V, T;
  std::vector<K> t1(SMALL), t2(SMALL);
  for (int cap= sz, d= 0; cap > 1; cap>>= 1, ++d)
   for (int o= 1 << d, e= 2 << d; o < e; ++o) {
    const int start= (o - (1 << d)) * cap;
    if (start >= m) continue;
    const int dl= deg(tr[2 * o]), dr= deg(tr[2 * o + 1]), ds= dl + dr;
    if (dl == 0 || dr == 0) continue;  // 片方が 1 なら、ブロックはそのまま (dr == 0 だけが起きる)
    K* b= v.data() + start;
    if (ds >= SMALL) {
     const int l= cyclic(ds);
     V.assign(b, ds, l);
     const K* t= T.product(V, sp[2 * o + 1], l, dr, ds);
     std::copy(t, t + dl, b);
     t= T.product(V, sp[2 * o], l, dl, ds), std::copy(t, t + dr, b + dl);
    } else {
     convolve_range<Conv>(b, ds, tr[2 * o + 1].data(), dr + 1, dr, ds, t1.data());
     convolve_range<Conv>(b, ds, tr[2 * o].data(), dl + 1, dl, ds, t2.data());
     std::copy(t1.begin(), t1.begin() + dl, b), std::copy(t2.begin(), t2.begin() + dr, b + dl);
    }
   }
 }
 // 下から G = G_L * P_R* + G_R * P_L* でまとめる。子のブロックは v[start, start + deg) にある。
 void combine(int m, std::vector<K>& v) const {
  Spectrum<Conv, K> A, B, T;
  std::vector<K> t1(SMALL), t2(SMALL);
  int top= 0;
  while ((2 << top) <= sz) ++top;
  for (int d= top - 1; d >= 0; --d)
   for (int o= 1 << d, e= 2 << d; o < e; ++o) {
    const int cap= sz >> d, start= (o - (1 << d)) * cap;
    if (start >= m) continue;
    const int dl= deg(tr[2 * o]), dr= deg(tr[2 * o + 1]), ds= dl + dr;
    if (dl == 0 || dr == 0) continue;
    K* b= v.data() + start;
    if (ds >= SMALL) {
     const int l= cyclic(ds);
     A.assign(b, dl, l), B.assign(b + dl, dr, l);
     const K* t= T.product_sum(A, sp[2 * o + 1], B, sp[2 * o], l, 0, ds);
     std::copy(t, t + ds, b);
    } else {
     convolve_range<Conv>(b, dl, tr[2 * o + 1].data(), dr + 1, 0, ds, t1.data());
     convolve_range<Conv>(b + dl, dr, tr[2 * o].data(), dl + 1, 0, ds, t2.data());
     for (int j= 0; j < ds; ++j) b[j]= t1[j] + t2[j];
    }
   }
 }
};
}  // namespace multipoint_internal

// f の x[0..m) での値。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> multipoint_eval(const std::vector<K>& f, const std::vector<K>& x) {
 const int m= int(x.size());
 std::vector<K> res(m);
 if (m == 0 || f.empty()) return res;
 if (f.size() == 1) {
  std::fill(res.begin(), res.end(), f[0]);
  return res;
 }
 const multipoint_internal::Tree<Conv, K> tree(x);
 std::vector<K> s= f;
 if (int(f.size()) > m) s= poly_divmod_fast<Conv>(f, std::vector<K>(tree.tr[1].rbegin(), tree.tr[1].rend())).second;
 std::vector<K> rv(m, K());
 for (int j= 0; j < int(s.size()); ++j) rv[m - 1 - j]= s[j];
 std::vector<K> v= fps::div<Conv>(rv, tree.tr[1], m);  // v = rv / P* の先頭 m 項
 tree.descend(m, v);
 std::copy(v.begin(), v.begin() + m, res.begin());
 return res;
}

// 点 (x_i, y_i) (i < n) を通る n - 1 次以下の多項式の係数。点は相異なること。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> interpolate(const std::vector<K>& x, const std::vector<K>& y) {
 const int n= int(x.size());
 assert(int(y.size()) == n);
 if (n == 0) return {};
 const multipoint_internal::Tree<Conv, K> tree(x);
 // rev(P')[j] = (n - j) P*[j]。P' を多点評価して P'(x_i) を作る。
 std::vector<K> rv(n);
 for (int j= 0; j < n; ++j) rv[j]= tree.tr[1][j] * K(n - j);
 std::vector<K> v= fps::div<Conv>(rv, tree.tr[1], n);
 tree.descend(n, v);
 for (int i= 0; i < n; ++i) v[i]= y[i] / v[i];
 tree.combine(n, v);
 std::vector<K> f(n);
 for (int j= 0; j < n; ++j) f[j]= v[n - 1 - j];
 return f;
}
