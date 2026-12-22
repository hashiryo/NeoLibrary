#pragma once
#include <algorithm>
#include <type_traits>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/naive.hpp"
#include "neo/base/core/convolve/ntt_graeffe.hpp"
#include "neo/base/core/convolve/ntt_tree.hpp"
#include "neo/base/core/poly/fps.hpp"
// [x^k] P(x)/Q(x) (Q(0) は可逆) と、定数係数の線形漸化式の第 k 項を、Bostan–Mori の方法で求める。
// T は可換環 (ZMod なら法は合成数でもよい) で、割り算は最初に Q(0) の逆元を掛けるときだけ。
// 1 段で Q(x) Q(-x) = V(x^2) と P(x) Q(-x) の偶数部か奇数部を作り、k を半分にする。Q = E(x^2) + x O(x^2)、
// P = Pe(x^2) + x Po(x^2) と分けると、V(y) = E(y)^2 - y O(y)^2、偶数部 = Pe E - y Po O、奇数部 = Po E - Pe O で、
// 半分の大きさの積 4 回で 1 段進む。
// 小さい d (40 以下) は、積を convolve_internal::conv (短い側が 16 以下ならスカラー、それより大きければ AVX2) で回す O(d^2 log k) の道。
// d が大きいときは O(M(d) log k) の道で、核が変換の口を持てば段を変換のまま回し (graeffe と doubling)、持たなければ畳み込みの共通の口 (convolve_range) で回す (E^2 と O^2 は同じ配列を 2 回渡して 2 乗の道に乗せる)。
// どちらも k が d より小さくなったら、Q の逆数を k+1 項作って内積で出す。
// procon-judge の self-poly-kth-term で書き比べた bmo を写したもの。
namespace linrec_internal {
using u32= unsigned;
using u64= unsigned long long;
// P と Q を半分の大きさの積で 1 段ずつ進め、k = 0 になったときの P(0) を返す (Q(0) で割る前)。
template <class Z> u32 zmod_small(const u32* P0, int lp, const u32* Q0, int lq, u64 k);
template <class Z> u32 zmod(std::vector<u32> P, std::vector<u32> Q, u64 k) {
 if(Q.size() <= 16 && P.size() <= 15) return zmod_small<Z>(P.data(), int(P.size()), Q.data(), int(Q.size()), k);
 const u32 M= Z::mod();
 auto sub= [&](u32 x, u32 y) { return x >= y ? x - y : x + M - y; };
 static thread_local std::vector<u32> E, O, Pe, Po, T1, T2;
 for(; k; k>>= 1) {
  while(!P.empty() && P.back() == 0) P.pop_back();
  if(P.empty()) return 0;
  const int lq= int(Q.size()), lp= int(P.size());
  const int ne= (lq + 1) / 2, no= lq / 2, npe= (lp + 1) / 2, npo= lp / 2;
  E.resize(ne), O.resize(no), Pe.resize(npe), Po.resize(npo);
  for(int i= 0; i < ne; ++i) E[i]= Q[2 * i];
  for(int i= 0; i < no; ++i) O[i]= Q[2 * i + 1];
  for(int i= 0; i < npe; ++i) Pe[i]= P[2 * i];
  for(int i= 0; i < npo; ++i) Po[i]= P[2 * i + 1];
  // V(y) = E^2 - y O^2 (長さ lq)
  T1.assign(2 * ne, 0), T2.assign(std::max(2 * no, 1), 0);
  convolve_internal::conv<Z>(E.data(), ne, E.data(), ne, T1.data(), 2 * ne - 1);
  if(no) convolve_internal::conv<Z>(O.data(), no, O.data(), no, T2.data(), 2 * no - 1);
  for(int i= 0; i < lq; ++i) Q[i]= sub(i < 2 * ne - 1 ? T1[i] : 0, i >= 1 && i - 1 < 2 * no - 1 ? T2[i - 1] : 0);
  if(k & 1) {  // Po E - Pe O
   const int l1= npo ? npo + ne - 1 : 0, l2= no ? npe + no - 1 : 0, len= std::max(l1, l2);
   T1.assign(len, 0), T2.assign(len, 0);
   if(l1) convolve_internal::conv<Z>(Po.data(), npo, E.data(), ne, T1.data(), l1);
   if(l2) convolve_internal::conv<Z>(Pe.data(), npe, O.data(), no, T2.data(), l2);
   P.resize(len);
   for(int i= 0; i < len; ++i) P[i]= sub(T1[i], T2[i]);
  } else {  // Pe E - y Po O
   const int l1= npe + ne - 1, l2= npo && no ? npo + no - 1 : 0, len= std::max(l1, l2 + 1);
   T1.assign(len, 0), T2.assign(len, 0);
   convolve_internal::conv<Z>(Pe.data(), npe, E.data(), ne, T1.data(), l1);
   if(l2) convolve_internal::conv<Z>(Po.data(), npo, O.data(), no, T2.data() + 1, l2);
   P.resize(len);
   for(int i= 0; i < len; ++i) P[i]= sub(T1[i], T2[i]);
  }
 }
 return P.empty() ? 0 : P[0];
}
// Q の長さが 16 以下で P の長さが 15 以下のとき。スタックの配列で、P(x) Q(-x) と Q(x) Q(-x) の要る偶奇の項だけを
// 出力ごとに u64 にためる (16 項以下なので M^2 < 2^60 の積が溢れない)。次数の小さい問いをたくさん聞くとき、作業の配列と
// 核を呼ぶ手間を省く。
template <class Z> u32 zmod_small(const u32* P0, int lp, const u32* Q0, int lq, u64 k) {
 const u32 M= Z::mod();
 u32 P[32]= {}, Q[32]= {}, Qm[32]= {};
 std::copy(P0, P0 + lp, P), std::copy(Q0, Q0 + lq, Q);
 for(; k; k>>= 1) {
  while(lp && P[lp - 1] == 0) --lp;
  if(!lp) return 0;
  for(int i= 0; i < lq; ++i) Qm[i]= (i & 1) && Q[i] ? M - Q[i] : Q[i];
  u32 nP[32], nQ[32];
  const int par= int(k & 1), np= (lp + lq - 1 - par + 1) / 2;
  for(int j= 0; j < np; ++j) {
   const int t= 2 * j + par;
   u64 s= 0;
   for(int i= std::max(0, t - lq + 1); i <= std::min(lp - 1, t); ++i) s+= u64(P[i]) * Qm[t - i];
   nP[j]= Z(s).val();
  }
  for(int j= 0; j < lq; ++j) {
   const int t= 2 * j;
   u64 s= 0;
   for(int i= std::max(0, t - lq + 1); i <= std::min(lq - 1, t); ++i) s+= u64(Q[i]) * Qm[t - i];
   nQ[j]= Z(s).val();
  }
  lp= std::min(np, 31);
  std::copy(nP, nP + lp, P), std::copy(nQ, nQ + lq, Q);
 }
 return lp ? P[0] : 0;
}
template <class T> std::vector<T> mul(const std::vector<T>& a, const std::vector<T>& b) {
 if(a.empty() || b.empty()) return {};
 std::vector<T> c(a.size() + b.size() - 1, T());
 for(std::size_t i= 0; i < a.size(); ++i)
  for(std::size_t j= 0; j < b.size(); ++j) c[i + j]+= a[i] * b[j];
 return c;
}
template <class T> T generic(std::vector<T> P, std::vector<T> Q, u64 k) {
 for(; k; k>>= 1) {
  if(P.empty()) return T();
  std::vector<T> Qm= Q;
  for(std::size_t i= 1; i < Qm.size(); i+= 2) Qm[i]= T() - Qm[i];  // 単項の - を持たない型 (GF2p64 など) のため
  const std::vector<T> U= mul(P, Qm), V= mul(Q, Qm);
  P.clear(), Q.clear();
  for(std::size_t i= k & 1; i < U.size(); i+= 2) P.push_back(U[i]);
  for(std::size_t i= 0; i < V.size(); i+= 2) Q.push_back(V[i]);
 }
 return P.empty() ? T() : P[0];
}
}  // namespace linrec_internal

namespace linrec_internal {
// T の既定の核が include されているか。このヘッダは核を include しないので、無ければ遅い道だけを使う。
template <class T> constexpr bool has_kernel_v= requires(const T* p) { default_kernel(p); };
template <class T, class Conv> constexpr bool fast_ok= !std::is_same_v<Conv, convolve_internal::Auto> || has_kernel_v<T>;
// d が大きいときの道。out[shift + i] += (a*b)[i] (neg なら引く)。a と b が同じ配列なら 2 乗の道に乗る。
template <class Conv, class K>
void mul_into(const std::vector<K>& a, const std::vector<K>& b, std::vector<K>& out, int shift, bool neg) {
 if (a.empty() || b.empty() || shift >= int(out.size())) return;
 const int c= std::min(int(out.size()) - shift, int(a.size() + b.size()) - 1);
 std::vector<K> t(c);
 convolve_range<Conv>(a.data(), int(a.size()), b.data(), int(b.size()), 0, c, t.data());
 if (neg)
  for (int i= 0; i < c; ++i) out[shift + i]-= t[i];
 else
  for (int i= 0; i < c; ++i) out[shift + i]+= t[i];
}
// 1 段。(P, Q, k) を (P', Q', k/2) に進める。odd なら P' は奇数部。
template <class Conv, class K> void bm_step(std::vector<K>& p, std::vector<K>& q, bool odd) {
 const int lp= int(p.size()), lq= int(q.size());
 std::vector<K> pe((lp + 1) / 2), po(lp / 2), e((lq + 1) / 2), o(lq / 2);
 for (int i= 0; i < int(pe.size()); ++i) pe[i]= p[2 * i];
 for (int i= 0; i < int(po.size()); ++i) po[i]= p[2 * i + 1];
 for (int i= 0; i < int(e.size()); ++i) e[i]= q[2 * i];
 for (int i= 0; i < int(o.size()); ++i) o[i]= q[2 * i + 1];
 std::vector<K> V(lq, K()), S((lp + 1) / 2 + (lq + 1) / 2 + 1, K());  // deg P >= deg Q でも S が入る大きさ
 mul_into<Conv, K>(e, e, V, 0, false);  // V = E^2 - y O^2
 mul_into<Conv, K>(o, o, V, 1, true);
 if (odd) {  // S = Po E - Pe O
  mul_into<Conv, K>(po, e, S, 0, false);
  mul_into<Conv, K>(pe, o, S, 0, true);
 } else {  // S = Pe E - y Po O
  mul_into<Conv, K>(pe, e, S, 0, false);
  mul_into<Conv, K>(po, o, S, 1, true);
 }
 while (!V.empty() && V.back() == K()) V.pop_back();
 while (!S.empty() && S.back() == K()) S.pop_back();
 q= std::move(V), p= std::move(S);
}
// bm_step と同じ段を、k が |q| より小さくなるまで核の変換の口で回す。|p| <= |q| であること。
// P(x) Q(-x) と Q(x) Q(-x) の要る偶奇の項を、graeffe で長さ半分の変換のまま取り、次の段の変換を doubling で作る。係数に戻すのは最後だけ。
template <class Kern, class K> void bm_transform(std::vector<K>& p, std::vector<K>& q, u64& k) {
 const u64 m= q.size();
 const int d= int(m) - 1;
 int l= 128;
 while (l < 2 * d) l*= 2;
 const int h= l / 2;
 // d が 2 の冪なら、Q(x) Q(-x) の最高次の項だけが x^0 に折り返す。d は偶数なので、係数は q_d^2。
 K top= d == h ? q[d] : K();
 std::vector<K> wp(l), wq(l);
 std::copy(p.begin(), p.end(), wp.begin()), std::copy(q.begin(), q.end(), wq.begin());
 Kern::forward(wp.data(), l, int(p.size()) <= h ? h : 0), Kern::forward(wq.data(), l, d < h ? h : 0);
 while (true) {
  if (k & 1) NttGraeffe<Kern>::template graeffe<1>(wp.data(), wp.data(), wq.data(), l);
  else NttGraeffe<Kern>::template graeffe<0>(wp.data(), wp.data(), wq.data(), l);
  NttGraeffe<Kern>::template graeffe<0>(wq.data(), wq.data(), wq.data(), l);
  if (top*= top, k/= 2; k < m) break;
  for (K* w : {wp.data(), wq.data()}) std::copy(w, w + h, w + h), NttTree<Kern>::doubling(w, w + h, h, w == wq.data() ? &top : nullptr);
 }
 Kern::inverse(wp.data(), h), Kern::inverse(wq.data(), h);
 p.assign(wp.begin(), wp.begin() + std::min(h, d + 1)), q.assign(wq.begin(), wq.begin() + d + 1);
 if (d == h) q[0]-= top, q[d]= top;
}
// [x^k] P/Q (Q[0] は 1 にそろえてある)。k が d より小さくなるまで段を回し、あとは Q の逆数で出す。
template <class Conv, class K> K div_at_fast(std::vector<K> p, std::vector<K> q, u64 k) {
 using Kern= kernel_t<Conv, K>;
 constexpr bool TRANS= convolve_internal::has_transform<Kern, K>;
 for (; k >= q.size() && !(TRANS && p.size() <= q.size()); k>>= 1) bm_step<Conv, K>(p, q, (k & 1) != 0);
 if constexpr (TRANS)
  if (k >= q.size()) bm_transform<Kern, K>(p, q, k);
 const int kk= int(k);
 const std::vector<K> iq= fps::inv<Conv>(q, kk + 1);
 K ret= K();
 const int len= std::min(kk + 1, int(p.size()));
 for (int i= 0; i < len; ++i) ret+= p[i] * iq[kk - i];
 return ret;
}
// out[0 .. len) = (a b) の lo 次から lo + len - 1 次。Fast なら Conv の範囲の積で、そうでなければ二重ループ。
template <bool Fast, class Conv, class K> void mul_window(const std::vector<K>& a, const std::vector<K>& b, int lo, int len, std::vector<K>& out) {
 out.assign(len > 0 ? len : 0, K());
 if (len <= 0) return;
 if constexpr (Fast) convolve_range<Conv>(a.data(), int(a.size()), b.data(), int(b.size()), lo, lo + len, out.data());
 else
  for (int k= lo; k < lo + len; ++k) {
   K s= K();
   for (int i= std::max(0, k - int(b.size()) + 1), e= std::min(int(a.size()) - 1, k); i <= e; ++i) s+= a[i] * b[k - i];
   out[k - lo]= s;
  }
}
// out[shift + i] += (a b)[i] (neg なら引く)。out の外は捨てる。
template <bool Fast, class Conv, class K> void mul_add_shifted(std::vector<K>& out, const std::vector<K>& a, const std::vector<K>& b, int shift, bool neg) {
 if (a.empty() || b.empty() || shift >= int(out.size())) return;
 const int c= std::min(int(out.size()) - shift, int(a.size() + b.size()) - 1);
 std::vector<K> t;
 mul_window<Fast, Conv, K>(a, b, 0, c, t);
 if (neg)
  for (int i= 0; i < c; ++i) out[shift + i]-= t[i];
 else
  for (int i= 0; i < c; ++i) out[shift + i]+= t[i];
}
// 1/g の係数の [l, r) を out に書く。g[0] = 1 で、g の先頭から使う。Fast のときは Conv の積と fps::inv。
// g = E(x^2) + x O(x^2)、W(y) = E(y)^2 - y O(y)^2 とすると、1/g の偶数番目は E/W、奇数番目は -O/W で、
// どちらも同じ分母 W を持つ。W を次の段の分母にして、要る窓 [l, r) を半分ずつ下ろす (l も r も半分になる)。
// 窓が先頭に届いたら (l < |g|)、先頭 r 項の逆元を作って切る。
template <bool Fast, class Conv, class K> void inv_range(std::vector<K>& out, std::vector<K> g, u64 l, u64 r) {
 if (l < g.size()) {
  std::vector<K> s;
  if constexpr (Fast) s= fps::inv<Conv>(g, int(r));
  else {
   s.assign(int(r), K());  // g[0] = 1 なので、割らずに漸化式で作れる
   for (std::size_t i= 0; i < r; ++i) {
    K t= K();
    for (std::size_t j= 1; j < g.size() && j <= i; ++j) t+= g[j] * s[i - j];
    s[i]= (i == 0 ? K(1) : K()) - t;
   }
  }
  out.assign(s.begin() + l, s.end());
  return;
 }
 const int n= int(g.size());
 std::vector<K> e((n + 1) / 2), o(n / 2);
 for (int i= 0; i < int(e.size()); ++i) e[i]= g[2 * i];
 for (int i= 0; i < int(o.size()); ++i) o[i]= g[2 * i + 1];
 std::vector<K> w(n, K());
 mul_add_shifted<Fast, Conv, K>(w, e, e, 0, false);  // W = E^2 - y O^2
 mul_add_shifted<Fast, Conv, K>(w, o, o, 1, true);
 while (!w.empty() && w.back() == K()) w.pop_back();
 // 分母の窓は、E を掛ける分 (E の次数) だけ手前から要る ((E/W) の i 次は 1/W の i - deg E 次まで使う)。
 const u64 l2= l / 2, r2= (r + 1) / 2, de= e.size() - 1;
 const u64 lt= l2 >= de ? l2 - de : 0;
 std::vector<K> t;
 inv_range<Fast, Conv, K>(t, std::move(w), lt, r2);
 // 偶数番目 s[2i] = (E/W)[i]、奇数番目 s[2i+1] = -(O/W)[i]。T は 1/W の lt からの窓。
 const int even_off= int(l & 1), odd_off= 1 - even_off, dl= int(l2 - lt);
 std::vector<K> ee, oo;
 mul_window<Fast, Conv, K>(e, t, int((l + 1) / 2 - lt), int((r + 1) / 2 - (l + 1) / 2), ee);
 mul_window<Fast, Conv, K>(o, t, dl, int(r / 2 - l / 2), oo);
 out.assign(int(r - l), K());
 for (int i= 0; i < int(ee.size()); ++i) out[even_off + 2 * i]= ee[i];
 for (int i= 0; i < int(oo.size()); ++i) out[odd_off + 2 * i]= K() - oo[i];
}
// [x^k] から m 項。1/Q の [k - |P| + 1, k + m) を inv_range で出してから、P との積で窓を取る。
template <bool Fast, class Conv, class K> std::vector<K> div_at_range_impl(std::vector<K> p, std::vector<K> q, u64 k, int m) {
 const int lp= int(p.size());
 const u64 l= k >= u64(lp - 1) ? k - (u64(lp) - 1) : 0;
 std::vector<K> s, out;
 inv_range<Fast, Conv, K>(s, std::move(q), l, k + u64(m));
 mul_window<Fast, Conv, K>(p, s, int(k - l), m, out);
 return out;
}
}  // namespace linrec_internal
// [x^k] P(x)/Q(x)。Q(0) は可逆であること。Conv は畳み込みの核 (省くと T の既定の核)。
// 核は T のあとのテンプレート引数 (linear_recurrence<Mint> と書く既存の呼び出しを壊さないため)。
template <class T, class Conv= convolve_internal::Auto> T div_at(std::vector<T> P, std::vector<T> Q, unsigned long long k) {
 assert(!Q.empty());
 // Q(0) = 1 にそろえる (段を進めても Q(0) は 1 のまま)。
 if(!(Q[0] == T(1))) {
  const T iv= T(1) / Q[0];
  for(auto& x: P) x*= iv;
  for(auto& x: Q) x*= iv;
 }
 if constexpr(linrec_internal::fast_ok<T, Conv>) {
  if(int(Q.size()) > 40) return linrec_internal::div_at_fast<Conv, T>(std::move(P), std::move(Q), k);
 }
 if constexpr(convolve_internal::is_zmod_v<T>) return T::raw(linrec_internal::zmod<T>(convolve_internal::to_u32(P), convolve_internal::to_u32(Q), k));
 else return linrec_internal::generic(P, Q, k);
}
// a_n = Σ_{j=1}^{d} c_j a_{n-j} (n ≥ d) の第 k 項。c = (c_1, ..., c_d)、a は初項 a_0, ..., a_{d-1} (d 個以上あれば先頭の
// d 個を使い、k がその範囲なら a_k を返す)。
template <class T, class Conv= convolve_internal::Auto> T linear_recurrence(const std::vector<T>& c, const std::vector<T>& a, unsigned long long k) {
 if(k < a.size()) return a[k];
 const int d= int(c.size());
 if(d == 0) return T();
 if(d == 1) {
  T r= a[0], b= c[0];
  for(; k; k>>= 1, b*= b)
   if(k & 1) r*= b;
  return r;
 }
 if constexpr(convolve_internal::is_zmod_v<T>) {
  if(d <= 15) {  // 配列をヒープに取らない: Q = 1 - Σ c_j x^j、P = (A Q) mod x^d
   using linrec_internal::u32, linrec_internal::u64;
   const u32 M= T::mod();
   u32 Q[16], P[16];
   Q[0]= T(1).val();
   for(int j= 1; j <= d; ++j) Q[j]= c[j - 1].val() ? M - c[j - 1].val() : 0;
   for(int i= 0; i < d; ++i) {
    u64 s= 0;
    for(int j= 0; j <= i; ++j) s+= u64(a[i - j].val()) * Q[j];
    P[i]= T(s).val();
   }
   return T::raw(linrec_internal::zmod_small<T>(P, d, Q, d + 1, k));
  }
 }
 if constexpr(linrec_internal::fast_ok<T, Conv>)
  if(d > 40) {  // 大きい d は畳み込みの共通の口で回す道。[x^k] に要る P の先頭だけ作る。
  std::vector<T> Q(d + 1);
  Q[0]= T(1);
  for(int j= 1; j <= d; ++j) Q[j]= T() - c[j - 1];
  const int plen= k < (unsigned long long)(d) ? int(k) + 1 : d;
  std::vector<T> P(plen);
  convolve_range<Conv>(a.data(), d, Q.data(), d + 1, 0, plen, P.data());
  return div_at<T, Conv>(std::move(P), std::move(Q), k);
 }
 std::vector<T> Q(d + 1);
 Q[0]= T(1);
 for(int j= 1; j <= d; ++j) Q[j]= T() - c[j - 1];
 std::vector<T> A(a.begin(), a.begin() + d), P= convolve_naive(A, Q);
 P.resize(d);
 if constexpr(convolve_internal::is_zmod_v<T>) return T::raw(linrec_internal::zmod<T>(convolve_internal::to_u32(P), convolve_internal::to_u32(Q), k));
 else return linrec_internal::generic(P, Q, k);
}
// [x^k], [x^{k+1}], ..., [x^{k+m-1}] の m 項 (P(x)/Q(x)、Q(0) は可逆)。引数の意味は div_at と同じで、返すのは長さ m の列。
// 1/Q の [k - deg P, k + m) の窓を、偶奇に分けて半分ずつ下ろして求め (Bostan–Mori の範囲版)、P との積で m 項を取る。
// 窓は [x^k] 1 項のときと違って両方の偶奇にまたがるので、項ごとに段を回すことはできない (1 段は片方の偶奇しか残さない)。
// 次数 d = |Q| が 40 以下のときと、核を include していないときは、素朴な積と漸化式の道を使う。
template <class T, class Conv= convolve_internal::Auto> std::vector<T> div_at_range(std::vector<T> P, std::vector<T> Q, unsigned long long k, int m) {
 assert(!Q.empty());
 assert(m >= 0);
 // 窓の終わり r = k + m が 64 bit をあふれず、r + 1 (段を下ろすときの (r + 1) / 2 で使う) も収まること
 assert(k + (unsigned long long)(m) >= k && k + (unsigned long long)(m) < ~0ull);
 if(m == 0) return {};
 if(m == 1) return {div_at<T, Conv>(std::move(P), std::move(Q), k)};
 // Q(0) = 1 にそろえる (窓を下ろしても 1 のまま)。
 if(!(Q[0] == T(1))) {
  const T iv= T(1) / Q[0];
  for(auto& x: P) x*= iv;
  for(auto& x: Q) x*= iv;
 }
 while(!P.empty() && P.back() == T()) P.pop_back();
 if(P.empty()) return std::vector<T>(m, T());
 if(Q.size() == 1) {  // 1/Q = 1 なので、P をそのまま k から写す
  std::vector<T> out(m, T());
  for(int i= 0; i < m && k + i < P.size(); ++i) out[i]= P[k + i];
  return out;
 }
 while(Q.size() > 1 && Q.back() == T()) Q.pop_back();
 if constexpr(linrec_internal::fast_ok<T, Conv>) {
  if(int(Q.size()) > 40) return linrec_internal::div_at_range_impl<true, Conv, T>(std::move(P), std::move(Q), k, m);
 }
 return linrec_internal::div_at_range_impl<false, Conv, T>(std::move(P), std::move(Q), k, m);
}
// a_n = Σ_{j=1}^{d} c_j a_{n-j} (n ≥ d) の第 k 項から m 項。引数の意味は linear_recurrence と同じ。
// P = (A Q) mod x^d を作って div_at_range に渡す (この P で P/Q は全項で a に一致する)。
template <class T, class Conv= convolve_internal::Auto> std::vector<T> linear_recurrence_range(const std::vector<T>& c, const std::vector<T>& a, unsigned long long k, int m) {
 assert(m >= 0);
 assert(k + (unsigned long long)(m) >= k && k + (unsigned long long)(m) < ~0ull);  // div_at_range と同じ (窓の終わりとその次の項)
 const int d= int(c.size());
 std::vector<T> out;
 if(d == 0) out.assign(m, T());
 else {
  std::vector<T> Q(d + 1);
  Q[0]= T(1);
  for(int j= 1; j <= d; ++j) Q[j]= T() - c[j - 1];
  const int plen= k + (unsigned long long)(m) <= (unsigned long long)(d) ? int(k) + m : d;
  std::vector<T> P;
  if constexpr(linrec_internal::fast_ok<T, Conv>) {
   if(d > 40) {
    P.resize(plen);
    convolve_range<Conv>(a.data(), d, Q.data(), d + 1, 0, plen, P.data());
   }
  }
  if(P.empty()) {
   std::vector<T> A(a.begin(), a.begin() + d);
   P= convolve_naive(A, Q);
   P.resize(plen);
  }
  out= div_at_range<T, Conv>(std::move(P), std::move(Q), k, m);
 }
 // 初項の範囲に入っている分は a をそのまま使う (linear_recurrence と同じ)。
 for(int i= 0; i < m; ++i)
  if(k + i < a.size()) out[i]= a[k + i];
 return out;
}
