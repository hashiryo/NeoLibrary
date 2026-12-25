#pragma once
// 合成羃。f(0) = 0、f'(0) != 0 の f に対して、f を k 回合成した f^{<k>} mod x^n を返す。
//   compositional_power(f, k, n): f^{<k>} mod x^n。k は unsigned long long。
// K は法が素数の ZMod で、n は法より小さいこと (fps::pow と compose_inv が K::mod() を読む)。
// 方法は noya2 の解説 https://noya2ruler.github.io/cp-editorials/yukicoder-3885/ の第 4〜7 章。
// f と合成可換な標準形 S を座標 J で作って (f ∘ J = J ∘ S)、f^{<k>} = J ∘ S^{<k>} ∘ J^{-1} で求める。
// 線形化できれば S = ax、g+1 次で止まれば代表元 a(x + cx^{g+1} + beta x^{2g+1}) から
// eta = c x^{g+1}/(1 + c rho x^g)、S = a R_1 (R_t は eta の流れ) を作る。
// J は Newton 法で求め、S^{<k>} = a^k R_k は R_k の満たす FPS 方程式を Newton 法で解いて求める。
// 手間は O(n log^2 n + log k)。核はテンプレート引数 Conv で受け、省くと既定の核になる。
#include <algorithm>
#include <cassert>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/nt/factorial.hpp"
#include "neo/base/core/poly/compose.hpp"
#include "neo/base/core/poly/compose_inv.hpp"
#include "neo/base/core/poly/fps.hpp"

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
 std::pair<std::vector<K>, std::vector<K>> rec(int l, int r, const std::vector<K>& p) {
  const int w= r - l;
  if (w == 1) {
   ans[l]= p[0];
   if (l + 1 == L) return { std::vector<K>{ K(1) }, std::vector<K>{ K() } };
   return { std::vector<K>{ -crho, c * K(deg_of(l)) }, std::vector<K>{ e_of(l) } };
  }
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

// 座標の Newton 法の 1 段 (第 6 章の Lift)。f ∘ J ≡ J ∘ S mod x^m の J を、N = min(2m - g - 1, n) まで上げる。
// 補正 u を u = eta v、v ∘ S - v = b (b = h / eta) とし、次数を g で割った余り s ごとに
// v_s = (a^s e^y - 1)^{-1}(D)(pi_s b) (a^s != 1)、または int (y/(e^y - 1))(D)(pi_s b) / eta dx (a^s = 1) を足す。
template <class Conv, class K>
std::vector<K> lift(const std::vector<K>& f, const std::vector<K>& J_in, const std::vector<K>& S, K c, K rho, K a, int g, int m, int n) {
 const int N= std::min(2 * m - g - 1, n);
 const int M= N - g - 1;
 const std::vector<K> fJ= compose<Conv>(f, J_in, N), JS= compose<Conv>(J_in, S, N);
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
}  // namespace compositional_power_internal

// f の k 回合成 f^{<k>} mod x^n の n 項。f[0] = 0、f[1] != 0、n < K::mod()。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> compositional_power(const std::vector<K>& f, unsigned long long k, int n) {
 assert(n >= 1);
 std::vector<K> res(n);
 if (n == 1) return res;
 assert(f.size() >= 2 && f[0] == K() && f[1] != K());
 const K a= f[1], ak= a.pow(k);
 std::vector<K> P{ K(), K(1) };
 int m= 2, t= 0;
 bool stopped= false;
 while (m < n) {
  auto st= compositional_power_internal::linear_step<Conv>(f, P, a, m, n);
  P= std::move(st.P), t= st.t;
  if (st.stopped) {
   stopped= true;
   break;
  }
  m= t;
 }
 if (!stopped) {
  // f^{<k>} = P ∘ (a^k x) ∘ P^{-1} mod x^n。
  const std::vector<K> inner= compositional_power_internal::substitute_linear(P, ak, n);
  const std::vector<K> Pinv= compose_inv<Conv>(P, n);
  return compose<Conv>(inner, Pinv, n);
 }
 const int g= t;
 auto sd= compositional_power_internal::seed<Conv>(f, a, P, g, n);
 const K c= sd.c, beta= sd.beta;
 const K rho= K(g + 1) * K(2).inv() - beta / (c * c);
 std::vector<K> J= std::move(sd.J0), S= compositional_power_internal::flow<Conv>(K(1), g, c, rho, n);
 for (K& x: S) x*= a;
 int m2= std::min(n, 2 * g + 2);
 while (m2 < n) {
  J= compositional_power_internal::lift<Conv>(f, J, S, c, rho, a, g, m2, n);
  m2= std::min(n, 2 * m2 - g - 1);
 }
 std::vector<K> Sk= compositional_power_internal::flow<Conv>(K(k), g, c, rho, n);
 for (K& x: Sk) x*= ak;
 const std::vector<K> inner= compose<Conv>(J, Sk, n);
 const std::vector<K> Jinv= compose_inv<Conv>(J, n);
 return compose<Conv>(inner, Jinv, n);
}
