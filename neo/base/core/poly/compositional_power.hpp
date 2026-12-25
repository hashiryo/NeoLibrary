#pragma once
// 合成羃。f(0) = 0、f'(0) != 0 の f に対して、f を k 回合成した f^{<k>} mod x^n と、
// 指数をずらした [x^{n-1}] f^{<k+i>} (i = 0, ..., n-1) を返す。
//   CompositionalPower<K, Conv> cp(f, n): 座標 J などの前処理を 1 回だけ行う。k は unsigned long long。
//     cp.power(k): f^{<k>} mod x^n。
//     cp.column(k): [x^{n-1}] f^{<k+i>} (i = 0, ..., n-1) の n 項。
//   compositional_power(f, k, n): f^{<k>} mod x^n。CompositionalPower を作って power(k) を呼ぶ。
//   compositional_power_column(f, k, n): [x^{n-1}] f^{<k+i>} の n 項。CompositionalPower を作って column(k) を呼ぶ。
// K は法が素数の ZMod で、n は法より小さいこと (fps::pow と compose_inv が K::mod() を読む)。
// 方法は noya2 の解説 https://noya2ruler.github.io/cp-editorials/yukicoder-3885/ の第 4〜7 章と応用 1。
// f と合成可換な標準形 S を座標 J で作って (f ∘ J = J ∘ S)、f^{<k>} = J ∘ S^{<k>} ∘ J^{-1} で求める。
// 線形化できれば S = ax、g+1 次で止まれば代表元 a(x + cx^{g+1} + beta x^{2g+1}) から
// eta = c x^{g+1}/(1 + c rho x^g)、S = a R_1 (R_t は eta の流れ) を作る。
// J は Newton 法で求め、S^{<k>} = a^k R_k は R_k の満たす FPS 方程式を Newton 法で解いて求める。
// column は同じ座標を作り、Lambda(P) = [x^{n-1}](P ∘ J^{-1}) = Σ_v lambda_v [x^v] P を使う。
// 手間は O(n log^2 n + log k)。核はテンプレート引数 Conv で受け、省くと既定の核になる。
#include <algorithm>
#include <cassert>
#include <optional>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/nt/factorial.hpp"
#include "neo/base/core/poly/compose.hpp"
#include "neo/base/core/poly/compose_inv.hpp"
#include "neo/base/core/poly/fps.hpp"
#include "neo/base/core/poly/geometric.hpp"
#include "neo/base/core/poly/sample_shift.hpp"
#include "neo/base/core/poly/taylor_shift.hpp"

namespace compositional_power_internal {
// f(ax) の先頭 n 項。f は n 項に満たなければ 0 とみなす。
template <class K> std::vector<K> substitute_linear(const std::vector<K>& f, K a, int n) {
 std::vector<K> g(n);
 K p= K(1);
 const int nf= std::min(n, int(f.size()));
 for (int i= 0; i < nf; ++i) g[i]= f[i] * p, p*= a;
 return g;
}
// 微分の先頭 n 項。
template <class K> std::vector<K> derivative(const std::vector<K>& f, int n) {
 std::vector<K> g(n);
 const int top= std::min(n, int(f.size()) - 1);
 for (int i= 0; i < top; ++i) g[i]= f[i + 1] * K(i + 1);
 return g;
}
// a - b の先頭 n 項。
template <class K> std::vector<K> subtract(const std::vector<K>& a, const std::vector<K>& b, int n) {
 std::vector<K> c(n);
 const int na= std::min(n, int(a.size())), nb= std::min(n, int(b.size()));
 for (int i= 0; i < n; ++i) {
  K x= i < na ? a[i] : K(), y= i < nb ? b[i] : K();
  c[i]= x - y;
 }
 return c;
}
// 分母の並び den (すべて 0 でない) の逆元を 1 回の逆元と前後の積で求める。
template <class K> std::vector<K> batch_inverse(const std::vector<K>& den) {
 std::vector<K> pref(den.size() + 1), inv(den.size());
 pref[0]= K(1);
 for (std::size_t i= 0; i < den.size(); ++i) pref[i + 1]= pref[i] * den[i];
 K r= pref.back().inv();
 for (std::size_t i= den.size(); i--;) inv[i]= pref[i] * r, r*= den[i];
 return inv;
}
// P + P' u の先頭 n 項。
template <class Conv, class K> std::vector<K> add_derivative_product(const std::vector<K>& P, const std::vector<K>& u, int n) {
 const std::vector<K> dP= derivative(P, n), t= convolve_range<Conv>(dP, u, 0, n);
 std::vector<K> res(n);
 for (int i= 0; i < n; ++i) res[i]= (i < int(P.size()) ? P[i] : K()) + t[i];
 return res;
}

// 線形化の Newton 法の 1 段 (第 5 章の LinearStep)。f ∘ P ≡ P ∘ (ax) mod x^m から
// f ∘ P ≡ P ∘ (ax) mod x^M (M = min(2m - 1, n)) を目指す。a^{i-1} = 1 の次数 i で h[i] != 0 なら、
// そこで止まって g = i - 1 と更新後の P を返す。
template <class K>
struct LinearStepResult {
 bool stopped;
 std::vector<K> P;
 int t;
};
template <class Conv, class K>
LinearStepResult<K> linear_step(const std::vector<K>& f, const std::vector<K>& P, K a, int m, int n) {
 const int M= std::min(2 * m - 1, n);
 const std::vector<K> Pax= substitute_linear(P, a, M);
 const std::vector<K> E= subtract(compose<Conv>(f, P, M), Pax, M);
 const std::vector<K> h= fps::div<Conv>(E, derivative(Pax, M), M);
 int stop= M;
 {
  K cur= a.pow(m - 1);
  for (int i= m; i < M; ++i, cur*= a)
   if (cur == K(1) && h[i] != K()) {
    stop= i;
    break;
   }
 }
 std::vector<K> u(M), pos_den;
 std::vector<int> pos;
 {
  K cur= a.pow(m - 1);
  for (int i= m; i < stop; ++i, cur*= a)
   if (cur != K(1)) pos.push_back(i), pos_den.push_back(cur - K(1));
 }
 const std::vector<K> inv= batch_inverse(pos_den);
 for (std::size_t k= 0; k < pos.size(); ++k) u[pos[k]]= h[pos[k]] * inv[k];
 std::vector<K> newP= add_derivative_product<Conv>(P, u, M);
 return {stop < M, std::move(newP), stop < M ? stop - 1 : M};
}

// 初期座標 (第 5 章の Seed)。線形化が g+1 次で止まったときの P から c, beta と
// f ∘ J_0 ≡ J_0 ∘ (aB) mod x^{min(n, 2g+2)} (B = x + c x^{g+1} + beta x^{2g+1}) を満たす J_0 を求める。
template <class K>
struct SeedResult {
 K c, beta;
 std::vector<K> J0;
};
template <class Conv, class K>
SeedResult<K> seed(const std::vector<K>& f, K a, const std::vector<K>& P_in, int g, int n) {
 const int M= std::min(2 * g + 2, n);
 const std::vector<K> Pax= substitute_linear(P_in, a, M);
 const std::vector<K> E= subtract(compose<Conv>(f, P_in, M), Pax, M);
 const std::vector<K> h= fps::div<Conv>(E, derivative(Pax, M), M);
 std::vector<K> v(M), w(M), den;
 std::vector<int> pos;
 {
  K cur= a.pow(g);
  for (int i= g + 1; i < M; ++i, cur*= a) {
   if (cur == K(1)) w[i]= h[i];
   else pos.push_back(i), den.push_back(cur - K(1));
  }
 }
 const std::vector<K> inv= batch_inverse(den);
 for (std::size_t k= 0; k < pos.size(); ++k) v[pos[k]]= h[pos[k]] * inv[k];
 const std::vector<K> P= add_derivative_product<Conv>(P_in, v, M);
 const K c= w[g + 1];
 const int lenV= M - g - 1;
 std::vector<K> wsh(lenV);
 for (int i= 0; i < lenV; ++i) wsh[i]= w[g + 1 + i];
 std::vector<K> V= fps::inv<Conv>(wsh, lenV);
 for (K& x: V) x*= c;
 Factorial<K> fact(M);
 const K kg= K(g);
 std::vector<K> T(M);
 for (int i= 0; i < std::min(g, lenV); ++i) T[i]= kg * V[i] * fact.inv(g - i);
 const K beta= g < lenV ? -c * V[g] : K();
 const unsigned long long e= K::mod() - K(g).inv().val();
 const std::vector<K> Tpow= fps::pow<Conv>(T, e, M);
 std::vector<K> H(M);
 for (int i= 1; i < M; ++i) H[i]= Tpow[i - 1];
 const std::vector<K> Linv= compose_inv<Conv>(H, M);
 std::vector<K> J0= compose<Conv>(P, Linv, M);
 return {c, beta, std::move(J0)};
}

// 流れ R_k (第 4 章の Flow)。R_k = x Q(x^g) で、W = Q^{-g} が W + c rho z log W = 1 - g c k z を満たすことを使う。
// 戻り値は x の係数列で、1 + gj 次の項に Q の j 次の係数が入る。k は体の元 (k mod p) を渡す。
template <class Conv, class K>
std::vector<K> flow(K k, int g, K c, K rho, int n) {
 std::vector<K> R(n);
 if (n <= 1) return R;
 const int L= (n - 1 + g - 1) / g;
 std::vector<K> W{ K(1) };
 const K crho= c * rho, gck= K(g) * c * k;
 int l= 1;
 while (l < L) {
  const int l2= std::min(2 * l, L);
  W.resize(l2, K());
  const std::vector<K> logW= fps::log<Conv>(W, l2);
  std::vector<K> P(l2);
  P[0]= W[0] - K(1);
  for (int i= 1; i < l2; ++i) P[i]= W[i] + crho * logW[i - 1];
  P[1]+= gck;
  std::vector<K> den= W;
  den[1]+= crho;
  const std::vector<K> num= convolve_range<Conv>(P, W, 0, l2);
  const std::vector<K> step= fps::div<Conv>(num, den, l2);
  for (int i= 0; i < l2; ++i) W[i]-= step[i];
  l= l2;
 }
 std::vector<K> neglog= fps::log<Conv>(W, L);
 const K neg_invg= -K(g).inv();
 for (K& x: neglog) x*= neg_invg;
 const std::vector<K> Q= fps::exp<Conv>(neglog, L);
 for (int j= 0; j < L; ++j) R[1 + g * j]= Q[j];
 return R;
}

// 次数を g で割った余りが s の列 d = s + gj (0 <= d < M) について、F(D)(pi_s b) の係数 <F, Z_d> を求める。
// Z_d は y の多項式の列で、Z_{d+g} = (c d y - c rho) Z_d + b_{d+g} + c rho b_d、Z_s = b_s を満たす。
// 返り値は j = 0, ..., L - 1 の順に <F, Z_{s+gj}> を並べたもの (F は長さ L)。
// 分割統治は第 6 章の内積の併合で、区間 [l, r) の列を C_r = P C_l + Q とまとめながら、右半分に渡す内積を middle_product で作る。
template <class Conv, class K>
struct FdResidue {
 const std::vector<K>& F;
 const std::vector<K>& b;
 int s, g, L;
 K c, crho;
 std::vector<K> ans;
 [[gnu::always_inline]] int deg_of(int j) const { return s + g * j; }
 [[gnu::always_inline]] K e_of(int j) const {
  const int d= deg_of(j);
  return b[d + g] + crho * b[d];
 }
 // 幅が 16 以下の区間は再帰を打ち切って直接進める (p_i = <F, y^i C_l> を使い、C_{l+t} の内積を順に取る)。
 std::pair<std::vector<K>, std::vector<K>> direct(int l, int r, const std::vector<K>& p) {
  const int w= r - l;
  std::vector<K> A{ K(1) }, B{ K() };
  for (int t= 0; t < w; ++t) {
   K val= K();
   for (int i= 0; i < int(A.size()); ++i) val+= A[i] * p[i];
   for (int i= 0; i < int(B.size()); ++i) val+= B[i] * F[i];
   ans[l + t]= val;
   if (l + t + 1 == L) break;
   const int j= l + t, d= deg_of(j);
   const K a1= c * K(d);
   std::vector<K> nA(A.size() + 1, K()), nB(B.size() + 1, K());
   for (int i= 0; i < int(A.size()); ++i) nA[i]-= crho * A[i], nA[i + 1]+= a1 * A[i];
   for (int i= 0; i < int(B.size()); ++i) nB[i]-= crho * B[i], nB[i + 1]+= a1 * B[i];
   nB[0]+= e_of(j);
   A.swap(nA), B.swap(nB);
  }
  A.resize(w + 1, K()), B.resize(w, K());
  return { std::move(A), std::move(B) };
 }
 std::pair<std::vector<K>, std::vector<K>> rec(int l, int r, const std::vector<K>& p) {
  const int w= r - l;
  if (w <= 16) return direct(l, r, p);
  const int m= (l + r) / 2, wl= m - l, wr= r - m;
  const std::vector<K> pl(p.begin(), p.begin() + wl);
  auto [P, Q]= rec(l, m, pl);
  const std::vector<K> Fw(F.begin(), F.begin() + w);
  const std::vector<K> mp1= middle_product<Conv>(p, P), mp2= middle_product<Conv>(Fw, Q);
  std::vector<K> pp(wr);
  for (int i= 0; i < wr; ++i) pp[i]= mp1[i] + (i < int(mp2.size()) ? mp2[i] : K());
  auto [U, V]= rec(m, r, pp);
  std::vector<K> UP= convolve_range<Conv>(U, P, 0, w + 1), UQ= convolve_range<Conv>(U, Q, 0, w);
  UP.resize(w + 1, K()), UQ.resize(w, K());
  for (int i= 0; i < int(V.size()) && i < w; ++i) UQ[i]+= V[i];
  return { std::move(UP), std::move(UQ) };
 }
 std::vector<K> run() {
  ans.assign(L, K());
  std::vector<K> p0(L);
  for (int i= 0; i < L; ++i) p0[i]= F[i] * b[s];
  rec(0, L, p0);
  return std::move(ans);
 }
};
template <class Conv, class K>
std::vector<K> apply_derivation_residue(const std::vector<K>& F, const std::vector<K>& b, int s, int g, K c, K rho, int M) {
 const int L= M <= s ? 0 : (M - 1 - s) / g + 1;
 if (L == 0) return std::vector<K>();
 FdResidue<Conv, K> d{ F, b, s, g, L, c, c * rho, std::vector<K>() };
 return d.run();
}

// L <= 16 の余り s について、FdResidue と同じ <F, Z_{s+gj}> (0 <= j < L) を配列で直接求める。
// F は逆数を取ったあとの係数、z は長さ L の出力。
template <class K>
void derivation_residue_small(const K* F, const std::vector<K>& b, int s, int g, K c, K crho, int L, K* z) {
 K p[16], A[17], B[17], nA[17], nB[17];
 const K c0= b[s];
 for (int i= 0; i < L; ++i) p[i]= F[i] * c0;
 int as= 1, bs= 1;
 A[0]= K(1), B[0]= K();
 for (int t= 0; t < L; ++t) {
  K val= K();
  for (int i= 0; i < as; ++i) val+= A[i] * p[i];
  for (int i= 0; i < bs; ++i) val+= B[i] * F[i];
  z[t]= val;
  if (t + 1 == L) break;
  const int d= s + g * t;
  const K a1= c * K(d);
  for (int i= 0; i <= as; ++i) nA[i]= K();
  for (int i= 0; i < as; ++i) nA[i]-= crho * A[i], nA[i + 1]+= a1 * A[i];
  for (int i= 0; i <= bs; ++i) nB[i]= K();
  for (int i= 0; i < bs; ++i) nB[i]-= crho * B[i], nB[i + 1]+= a1 * B[i];
  nB[0]+= b[d + g] + crho * b[d];
  ++as, ++bs;
  for (int i= 0; i < as; ++i) A[i]= nA[i];
  for (int i= 0; i < bs; ++i) B[i]= nB[i];
 }
}

// 流れの補題 (第 3 章)。S = a R_1 のとき J ∘ S^{<t>} = exp(tD)(J ∘ (a^t x))。
// F = e^{t y}、b = J ∘ (a^t x)、D(w) = eta w' として F(D)(b) の先頭 n 項を返す。
// 第 6 章からは、S を陽に作らずに J ∘ S を求めるのに使う (補遺 A1)。k は体の元 (k mod p) を渡す。
template <class Conv, class K>
std::vector<K> apply_flow_derivation(const std::vector<K>& J, K at, K t, int g, K c, K rho, int n) {
 std::vector<K> b= substitute_linear(J, at, n);
 const int Lmax= n <= 0 ? 0 : (n - 1) / g + 1;
 Factorial<K> fact(Lmax);
 std::vector<K> F(Lmax);
 K tp= K(1);
 for (int j= 0; j < Lmax; ++j) F[j]= tp * fact.finv(j), tp*= t;
 std::vector<K> res(n, K());
 for (int s= 0; s < g; ++s) {
  const int L= n <= s ? 0 : (n - 1 - s) / g + 1;
  if (L == 0) continue;
  const std::vector<K> z= apply_derivation_residue<Conv>(F, b, s, g, c, rho, n);
  for (int j= 0; j < L; ++j) res[s + g * j]= z[j];
 }
 return res;
}

// 座標の Newton 法の 1 段 (第 6 章の Lift)。f ∘ J ≡ J ∘ S mod x^m の J を、N = min(2m - g - 1, n) まで上げる。
// S = a R_1 で、J ∘ S = apply_flow_derivation(J, a, 1, ...) (補遺 A1) を使って求める。
// 補正 u を u = eta v、v ∘ S - v = b (b = h / eta) とし、次数を g で割った余り s ごとに
// v_s = (a^s e^y - 1)^{-1}(D)(pi_s b) (a^s != 1)、または int (y/(e^y - 1))(D)(pi_s b) / eta dx (a^s = 1) を足す。
template <class Conv, class K>
std::vector<K> lift(const std::vector<K>& f, const std::vector<K>& J_in, K c, K rho, K a, int g, int m, int n) {
 const int N= std::min(2 * m - g - 1, n);
 const int M= N - g - 1;
 const std::vector<K> fJ= compose<Conv>(f, J_in, N), JS= apply_flow_derivation<Conv>(J_in, a, K(1), g, c, rho, N);
 const std::vector<K> E= subtract(fJ, JS, N);
 const std::vector<K> h= fps::div<Conv>(E, derivative(JS, N), N);
 // b = h / eta = (h / x^{g+1}) (1 + c rho x^g) / c mod x^M。
 const K inv_c= c.inv(), crho= c * rho;
 std::vector<K> b(M);
 for (int i= 0; i < M; ++i) b[i]= h[i + g + 1] * inv_c + rho * h[i + 1];
 Factorial<K> fact(M);
 std::vector<K> v(M);
 K lam= K(1);
 for (int s= 0; s < g; ++s, lam*= a) {
  const int L= M <= s ? 0 : (M - 1 - s) / g + 1;
  if (L == 0) continue;
  if (L <= 16) {
   // g が大きくて余りごとの列が短いときは、fps::inv と FdResidue の用意を省いて直接求める。
   K raw[16], ginv[16], z[16];
   for (int j= 0; j < L; ++j) raw[j]= lam != K(1) ? (j == 0 ? lam - K(1) : lam * fact.finv(j)) : fact.finv(j + 1);
   ginv[0]= raw[0].inv();
   for (int i= 1; i < L; ++i) {
    K sm= K();
    for (int j= 1; j <= i; ++j) sm+= raw[j] * ginv[i - j];
    ginv[i]= -sm * ginv[0];
   }
   derivation_residue_small(ginv, b, s, g, c, crho, L, z);
   for (int j= 0; j < L; ++j) {
    const int i= s + g * j;
    if (lam != K(1)) {
     v[i]+= z[j];
    } else if (i > 0) {
     const K numer= (j + 1 < L ? z[j + 1] : K()) + crho * z[j];
     v[i]+= numer * inv_c * fact.inv(i);
    }
   }
   continue;
  }
  std::vector<K> F(L);
  if (lam != K(1)) {
   F[0]= lam - K(1);
   for (int j= 1; j < L; ++j) F[j]= lam * fact.finv(j);
  } else {
   for (int j= 0; j < L; ++j) F[j]= fact.finv(j + 1);
  }
  F= fps::inv<Conv>(F, L);
  const std::vector<K> z= apply_derivation_residue<Conv>(F, b, s, g, c, rho, M);
  for (int j= 0; j < L; ++j) {
   const int i= s + g * j;
   if (lam != K(1)) {
    v[i]+= z[j];
   } else if (i > 0) {
    // [x^i] int z/eta dx = ([x^{i+g}]z + c rho [x^i]z) / (c i)。z は余り s の次数にしか現れない。
    const K numer= (j + 1 < L ? z[j + 1] : K()) + crho * z[j];
    v[i]+= numer * inv_c * fact.inv(i);
   }
  }
 }
 // u = eta v は (1 + c rho x^g) u = c x^{g+1} v を低次から順に解く。
 std::vector<K> u(N);
 for (int i= 0; i < N; ++i) {
  K val= i >= g + 1 && i - g - 1 < M ? c * v[i - g - 1] : K();
  if (i >= g) val-= crho * u[i - g];
  u[i]= val;
 }
 const std::vector<K> dJ= derivative(J_in, N), d2J= derivative(dJ, N);
 const std::vector<K> t1= convolve_range<Conv>(dJ, u, 0, N);
 const std::vector<K> u2= convolve_range<Conv>(u, u, 0, N);
 const std::vector<K> t2= convolve_range<Conv>(d2J, u2, 0, N);
 const K half= K(2).inv();
 std::vector<K> res(N);
 for (int i= 0; i < N; ++i) res[i]= (i < int(J_in.size()) ? J_in[i] : K()) + t1[i] + half * t2[i];
 return res;
}

// 座標 J と標準形の係数。線形化できたときは linear = true で J = P、S = ax (g, c, rho は使わない)。
// 線形化が g+1 次で止まったときは J を精度 n まで求め、S = a R_1、eta = c x^{g+1}/(1 + c rho x^g)。
// S は陽に作らない (J ∘ S は流れの補題で exp(D)(J ∘ (a x)) として求める)。
template <class K>
struct Coordinate {
 bool linear;
 std::vector<K> J;
 K a, c, rho;
 int g;
};
template <class Conv, class K>
Coordinate<K> build_coordinate(const std::vector<K>& f, int n) {
 const K a= f[1];
 std::vector<K> P{ K(), K(1) };
 int t= 0;
 bool stopped= false;
 // 精度を n から逆算する (LinearStep で mod x^M まで進めるには m >= ceil((M + 1) / 2) で足りる)。
 // 目標 T が 2m - 2 の段は M を 1 つ手前で打ち切ることになる。そこで止まったときは、Seed に渡す
 // P の高次の係数が変わらないよう、同じ段を元の M = min(2m - 1, n) でやり直す。
 std::vector<int> targets;
 for (int tt= n; tt > 2; tt= (tt + 2) / 2) targets.push_back(tt);
 int m= 2;
 for (auto it= targets.rbegin(); it != targets.rend(); ++it) {
  const int T= *it;
  auto st= linear_step<Conv>(f, P, a, m, std::min(T, n));
  if (st.stopped && T < std::min(2 * m - 1, n)) st= linear_step<Conv>(f, P, a, m, n);
  P= std::move(st.P), t= st.t;
  if (st.stopped) {
   stopped= true;
   break;
  }
  m= T;
 }
 if (!stopped) return { true, std::move(P), a, K(), K(), 0 };
 const int g= t;
 auto sd= seed<Conv>(f, a, P, g, n);
 const K c= sd.c, beta= sd.beta;
 const K rho= K(g + 1) * K(2).inv() - beta / (c * c);
 std::vector<K> J= std::move(sd.J0);
 // Lift の精度も n から逆算する。mod x^N まで進めるには m >= ceil((N + g + 1) / 2) で足りるので、
 // N を n, ceil((n + g + 1) / 2), ... と半分にして m0 = min(n, 2g + 2) 以下になったら止める。
 // こうすると N が 2 の冪をわずかに超えることがなくなり、畳み込みの長さの切り上げが抑えられる。
 const int m0= std::min(n, 2 * g + 2);
 targets.clear();
 for (int tt= n; tt > m0; tt= (tt + g + 2) / 2) targets.push_back(tt);
 int m2= m0;
 for (auto it= targets.rbegin(); it != targets.rend(); ++it) {
  J= lift<Conv>(f, J, c, rho, a, g, m2, *it);
  m2= *it;
 }
 return { false, std::move(J), a, c, rho, g };
}

// lambda_v = [x^d] (J^{-1})^v (0 <= v <= d)。lambda_0 = 0。J = x + ... のとき Lagrange の反転公式から
// lambda_v = (v / d) [x^{d-v}] (x / J)^d なので、exp(d log(x / J)) を求める。
template <class Conv, class K>
std::vector<K> compose_inv_weights(const std::vector<K>& J, int d) {
 std::vector<K> lam(d + 1);
 if (d == 0) return lam;
 std::vector<K> jx(d);
 for (int i= 0; i < d; ++i) jx[i]= i + 1 < int(J.size()) ? J[i + 1] : K();
 const std::vector<K> xJ= fps::inv<Conv>(jx, d);
 std::vector<K> lg= fps::log<Conv>(xJ, d);
 const K dk= K(d);
 for (K& x: lg) x*= dk;
 const std::vector<K> U= fps::exp<Conv>(lg, d);
 const K inv_d= dk.inv();
 for (int v= 1; v <= d; ++v) lam[v]= K(v) * inv_d * U[d - v];
 return lam;
}

// 導分 D(w) = eta w' (eta = c x^{g+1}/(1 + c rho x^g)) の係数行列の列 Z_v = Σ_i ([x^v] D^i(b)) y^i を使い、
// 次数を g で割った余りが s の列 C_j = Z_{s+gj} (0 <= j < L) の重み付き和 W_s = Σ_j lam_{s+gj} C_j を分割統治で求める。
// 列は C_0 = b_s、C_{j+1} = A_j C_j + e_j (A_j = c(s+gj) y - c rho、e_j = b_{s+g(j+1)} + c rho b_{s+gj}、
// 最終列は A = 1、e = 0) を満たす。区間 [l, r) では C_r = A C_l + B と Σ_{j=l}^{r-1} lam_{s+gj} C_j = U C_l + V を求め、
// 左右の子を (A_R A_L, A_R B_L + B_R, U_L + U_R A_L, V_L + U_R B_L + V_R) に併合する。
// 返り値は [y^i] W_s (0 <= i < L)。
template <class Conv, class K>
struct FdWeightedSum {
 const std::vector<K>& b;  // J
 const std::vector<K>& lam;  // lambda_v
 int s, g, L;
 K c, crho;
 struct Node {
  std::vector<K> A, B, U, V;
 };
 [[gnu::always_inline]] int deg_of(int j) const { return s + g * j; }
 Node direct(int l, int r) const {
  const int w= r - l;
  std::vector<K> A{ K(1) }, B{ K() }, U{ K() }, V{ K() };
  for (int j= l; j < r; ++j) {
   const K lw= lam[deg_of(j)];
   if (U.size() < A.size()) U.resize(A.size(), K());
   for (int i= 0; i < int(A.size()); ++i) U[i]+= lw * A[i];
   if (V.size() < B.size()) V.resize(B.size(), K());
   for (int i= 0; i < int(B.size()); ++i) V[i]+= lw * B[i];
   if (j + 1 == L) break;  // 最終列の次は使わない (A_j = 1、e_j = 0)
   const int d= deg_of(j);
   const K a1= c * K(d);
   std::vector<K> nA(A.size() + 1, K()), nB(B.size() + 1, K());
   for (int i= 0; i < int(A.size()); ++i) nA[i]-= crho * A[i], nA[i + 1]+= a1 * A[i];
   for (int i= 0; i < int(B.size()); ++i) nB[i]-= crho * B[i], nB[i + 1]+= a1 * B[i];
   nB[0]+= b[deg_of(j + 1)] + crho * b[d];
   A.swap(nA), B.swap(nB);
  }
  A.resize(w + 1, K()), B.resize(w, K()), U.resize(w, K()), V.resize(w, K());
  return { std::move(A), std::move(B), std::move(U), std::move(V) };
 }
 Node rec(int l, int r) const {
  const int w= r - l;
  if (w <= 16) return direct(l, r);
  const int m= (l + r) / 2;
  Node Lf= rec(l, m), Rt= rec(m, r);
  Node res;
  res.A= convolve_range<Conv>(Rt.A, Lf.A, 0, w + 1);
  res.A.resize(w + 1, K());
  res.B= convolve_range<Conv>(Rt.A, Lf.B, 0, w);
  res.B.resize(w, K());
  for (int i= 0; i < int(Rt.B.size()) && i < w; ++i) res.B[i]+= Rt.B[i];
  res.U= convolve_range<Conv>(Rt.U, Lf.A, 0, w);
  res.U.resize(w, K());
  for (int i= 0; i < int(Lf.U.size()) && i < w; ++i) res.U[i]+= Lf.U[i];
  res.V= convolve_range<Conv>(Rt.U, Lf.B, 0, w);
  res.V.resize(w, K());
  for (int i= 0; i < int(Lf.V.size()) && i < w; ++i) res.V[i]+= Lf.V[i];
  for (int i= 0; i < int(Rt.V.size()) && i < w; ++i) res.V[i]+= Rt.V[i];
  return res;
 }
 std::vector<K> run() const {
  std::vector<K> W(L, K());
  if (L == 0) return W;
  Node root= rec(0, L);
  const K c0= b[s];
  for (int i= 0; i < L; ++i) W[i]= root.U[i] * c0 + root.V[i];
  return W;
 }
};
template <class Conv, class K>
std::vector<K> apply_derivation_weighted_sum(const std::vector<K>& J, const std::vector<K>& lam, int s, int g, K c, K rho, int d) {
 const int L= s > d ? 0 : (d - s) / g + 1;
 if (L == 0) return std::vector<K>();
 FdWeightedSum<Conv, K> ws{ J, lam, s, g, L, c, c * rho };
 return ws.run();
}
}  // namespace compositional_power_internal

// 合成羃の型。f と n を受け取り、k に依らない前処理 (座標 J、J の逆関数、column の重みと Q_r) を
// 持ち回して、k を変えた power と column の問い合わせに答える。
// コンストラクタで座標 J を作る。J の逆関数は power を初めて呼んだときに、
// column の重みと Q_r は column を初めて呼んだときに作る (power だけ使う人には column の前処理を掛けない)。
// f[0] = 0、f[1] != 0、n < K::mod()。n = 1 のときは f を読まず、power も column も 0 を 1 つ返す。
template <class K, class Conv= convolve_internal::Auto>
class CompositionalPower {
 public:
  CompositionalPower(const std::vector<K>& f, int n) : n_(n) {
   assert(n >= 1);
   if (n == 1) return;
   assert(f.size() >= 2 && f[0] == K() && f[1] != K());
   auto coord= compositional_power_internal::build_coordinate<Conv>(f, n);
   linear_= coord.linear;
   a_= coord.a;
   J_= std::move(coord.J);
   g_= coord.g;
   c_= coord.c;
   rho_= coord.rho;
  }
  // f^{<k>} mod x^n の n 項。
  std::vector<K> power(unsigned long long k) const {
   std::vector<K> res(n_);
   if (n_ == 1) return res;
   if (!Jinv_) Jinv_= compose_inv<Conv>(J_, n_);
   const K ak= a_.pow(k);
   std::vector<K> inner;
   if (linear_) {
    // f^{<k>} = J ∘ (a^k x) ∘ J^{-1} mod x^n。
    inner= compositional_power_internal::substitute_linear(J_, ak, n_);
   } else {
    // J ∘ S^{<k>} = exp(kD)(J ∘ (a^k x)) (流れの補題)。S^{<k>} を陽に作ると flow がもう 1 回要る。
    inner= compositional_power_internal::apply_flow_derivation<Conv>(J_, ak, K(k), g_, c_, rho_, n_);
   }
   return compose<Conv>(inner, *Jinv_, n_);
  }
  // [x^{n-1}] f^{<k+i>} (i = 0, ..., n-1) の n 項。
  // f^{<t>} = J ∘ S^{<t>} ∘ J^{-1} で、Lambda(P) = [x^{n-1}](P ∘ J^{-1}) = Σ_v lambda_v [x^v] P とおく。
  // lambda_v = [x^{n-1}] (J^{-1})^v (1 <= v <= n-1)。
  // 線形化できたときは S = ax、J ∘ S^{<t>} の v 次係数は a^{vt} [x^v] J なので、ans_t = P(a^t) (P(z) = Σ_v lambda_v [x^v] J z^v)。
  // a^k, a^{k+1}, ..., a^{k+n-1} での等比点評価で求める。
  // g+1 次で止まったときは S = a R_1、J = Σ_s J_s (J_s は次数の余りが s の項) とし、流れの補題から
  // ans_t = Σ_s a^{st} P_s(t)。P_s(T) = Σ_i [y^i] W_s T^i / i!、
  // W_s = Σ_j lambda_{s+gj} Z_{s+gj} (Z_v = Σ_i ([x^v] D^i(J)) y^i、D(w) = eta w')。
  // W_s は F(D)(b) の転置の分割統治 (FdWeightedSum) で求め、Q_r(T) = Σ_s a^{sr} P_s(T) を g 本作って
  // ans_t = Q_{t mod g}(t) を t = k, ..., k+n-1 で評価する (間隔 g の等間隔評価)。
  // lambda、P、Q_r は k に依らないので、初めて column を呼んだときに作って保持する。
  std::vector<K> column(unsigned long long k) const {
   std::vector<K> ans(n_);
   if (n_ == 1) return ans;
   if (!col_) col_.emplace(build_column());
   const ColumnData& cd= *col_;
   if (linear_) return multipoint_eval_geometric<Conv>(cd.P, a_.pow(k), a_, n_);
   const int g= g_, Lmax= cd.Lmax;
   // ans_i = Q_{t mod g}(t) (t = k + i)。余り r の t は k + delta, k + delta + g, ... (delta = (r - k mod g) mod g)。
   if (Lmax <= 32) {
    // 次数が小さいので Horner 法で各点を直接評価する。
    const K step= K(g);
    for (int r= 0; r < g; ++r) {
     const int delta= (r - int(k % g) + g) % g;
     K t= K(k) + K(delta);
     for (int i= delta; i < n_; i+= g, t+= step) {
      K val= K();
      for (int j= Lmax - 1; j >= 0; --j) val= val * t + cd.Q[r][j];
      ans[i]= val;
     }
    }
   } else {
    // R(x) = Q_r(t0 + g x) に直し、0, 1, ..., m-1 での値を sample_points_eval で求める。
    const K step= K(g), inv_g= step.inv();
    std::vector<K> gp(Lmax);
    gp[0]= K(1);
    for (int j= 1; j < Lmax; ++j) gp[j]= gp[j - 1] * step;
    for (int r= 0; r < g; ++r) {
     const int delta= (r - int(k % g) + g) % g;
     const int m= (n_ - 1 - delta) / g + 1;
     const unsigned long long t0= k + delta;
     std::vector<K> q(Lmax);
     for (int j= 0; j < Lmax; ++j) q[j]= cd.Q[r][j] * gp[j];
     q= taylor_shift<Conv>(q, K(t0) * inv_g);
     int len= Lmax;
     while (len > 0 && q[len - 1] == K()) --len;
     std::vector<K> vals;
     if (len == 0) {
      vals.assign(m, K());
     } else if (m >= len) {
      q.resize(len);
      vals= sample_points_eval<Conv>(q, m);
     } else {
      vals= sample_points_eval<Conv>(q, len);
      vals.resize(m);
     }
     for (int i= 0; i < m; ++i) ans[delta + g * i]= vals[i];
    }
   }
   return ans;
  }
 private:
  struct ColumnData {
   std::vector<K> P;  // 線形化できたとき: P(z) = Σ_v lambda_v [x^v] J z^v の係数
   int Lmax= 0;  // 線形化が止まったとき: Q_r の次数の上限
   std::vector<std::vector<K>> Q;  // 線形化が止まったとき: Q_r (0 <= r < g)
  };
  // column だけの前処理 (重み lambda と P、または Q_r) を作る。
  ColumnData build_column() const {
   const int d= n_ - 1;
   const std::vector<K> lam= compositional_power_internal::compose_inv_weights<Conv>(J_, d);
   ColumnData cd;
   if (linear_) {
    cd.P.assign(d + 1, K());
    for (int v= 1; v <= d; ++v) cd.P[v]= lam[v] * (v < int(J_.size()) ? J_[v] : K());
    return cd;
   }
   const int g= g_, Lmax= d / g + 1;
   cd.Lmax= Lmax;
   cd.Q.assign(g, std::vector<K>(Lmax, K()));
   Factorial<K> fact(Lmax);
   // Q_r = Σ_s a^{sr} P_s を g 本作る。Q_r は T の単項式の係数列 (長さ Lmax)。
   if (g <= 64) {
    // 本数が少ないので直接足す。Σ_s L_s = d + 1 なので O(g * d)。
    K as= K(1);
    for (int s= 0; s < g; ++s, as*= a_) {
     std::vector<K> W= compositional_power_internal::apply_derivation_weighted_sum<Conv>(J_, lam, s, g, c_, rho_, d);
     for (int i= 0; i < int(W.size()); ++i) W[i]*= fact.finv(i);
     K f_= K(1);
     for (int r= 0; r < g; ++r, f_*= as)
      for (int i= 0; i < int(W.size()); ++i) cd.Q[r][i]+= f_ * W[i];
    }
   } else {
    // 次数ごとに、P_s の係数を 1, a, ..., a^{g-1} 上で等比点評価して Q_r を作る。
    std::vector<std::vector<K>> P(g);
    for (int s= 0; s < g; ++s) {
     P[s]= compositional_power_internal::apply_derivation_weighted_sum<Conv>(J_, lam, s, g, c_, rho_, d);
     for (int i= 0; i < int(P[s].size()); ++i) P[s][i]*= fact.finv(i);
    }
    std::vector<K> cv(g);
    for (int l= 0; l < Lmax; ++l) {
     for (int s= 0; s < g; ++s) cv[s]= l < int(P[s].size()) ? P[s][l] : K();
     const std::vector<K> vals= multipoint_eval_geometric<Conv>(cv, K(1), a_, g);
     for (int r= 0; r < g; ++r) cd.Q[r][l]= vals[r];
    }
   }
   return cd;
  }
  int n_;
  bool linear_= false;
  K a_;
  int g_= 0;
  K c_, rho_;
  std::vector<K> J_;
  mutable std::optional<std::vector<K>> Jinv_;
  mutable std::optional<ColumnData> col_;
};

// f の k 回合成 f^{<k>} mod x^n の n 項。f[0] = 0、f[1] != 0、n < K::mod()。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> compositional_power(const std::vector<K>& f, unsigned long long k, int n) {
 return CompositionalPower<K, Conv>(f, n).power(k);
}

// [x^{n-1}] f^{<k+i>} (i = 0, ..., n-1) の n 項。f[0] = 0、f[1] != 0、n < K::mod()。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> compositional_power_column(const std::vector<K>& f, unsigned long long k, int n) {
 return CompositionalPower<K, Conv>(f, n).column(k);
}
