#pragma once
#include <algorithm>
#include <utility>
#include <vector>
#include "neo/base/core/convolve/naive.hpp"
#include "neo/base/core/poly/poly_divmod.hpp"
// 素数 p を法とする多項式 f (0 でない) を、monic な既約多項式の積に分解する。返すのは (既約因子、重複度) の組で、順は決めて
// いない。f の最高次の係数は落とす (monic にしてから分解する)。Z は ZMod (法は素数)。FFT を使わない素朴な形で、次数 100
// 程度までを想定している。
// 1. 平方因子なしの分解: f' と gcd を取る Yun の方法。f' = 0 の部分は f = h(x^p) なので h に直して重複度を p 倍する。
// 2. 次数ごとの分解: 法 s での Frobenius h -> h^p を、行 x^{ip} mod s を並べた行列で O(n^2) で当て、gcd(s, x^{p^d} - x)。
// 3. 同じ次数 d の積の分解: 乱択の a について、p が奇数なら gcd(g, a^{(p^d - 1)/2} - 1)、p = 2 なら
//    gcd(g, a + a^2 + ... + a^{2^{d-1}})。
// 余りは rev(m)^{-1} を先に作る Barrett の形で求め、法 m ごとに 1 回だけ作る。Frobenius の行列の掛け算は、行ごとに
// 掛ける数が決まっているので、Shoup の足し掛け (poly_divmod.hpp の add_mul) を 8 個ずつ回す。
// procon-judge の yosupo-factorization-of-polynomials で書き比べた naive を、法の型を引数にしたもの。
namespace polyfactor_internal {
using u32= unsigned;
using u64= unsigned long long;
using trim_internal::trim;
template <class Z> using poly= std::vector<Z>;
template <class Z> int deg(const poly<Z>& a) { return int(a.size()) - 1; }
template <class Z> void monic(poly<Z>& a) {
 if(a.empty()) return;
 const Z il= a.back().inv();
 for(auto& x: a) x*= il;
}
template <class Z> poly<Z> mul(const poly<Z>& a, const poly<Z>& b) { return convolve_naive(a, b); }
template <class Z> poly<Z> quo(const poly<Z>& a, const poly<Z>& b) { return poly_divmod(a, b).first; }
template <class Z> poly<Z> deriv(const poly<Z>& a) {
 poly<Z> r(a.size() > 1 ? a.size() - 1 : 0);
 for(size_t i= 1; i < a.size(); ++i) r[i - 1]= a[i] * Z(i);
 trim(r);
 return r;
}
// monic な f (次数 N) を法とする余り。inv = rev(f)^{-1} mod x^{max(N-1, 1)} を先に作り、Barrett の形で求める。
template <class Z> struct Mod {
 int N;
 std::vector<u32> f, inv;  // どちらも M 未満
 // invlen は rev(f)^{-1} の必要な長さ (余りの分子の次数 - N + 1 の上限)。省くと N - 1。
 explicit Mod(const poly<Z>& f_, int invlen= 0): N(int(f_.size()) - 1), f(f_.size()) {
  for(int i= 0; i <= N; ++i) f[i]= f_[i].val();
  const int L= std::max({N - 1, 1, invlen});
  inv.assign(L, 0), inv[0]= 1;
  for(int k= 1; k < L; ++k) {
   u64 s= 0;
   Z acc(0);
   for(int j= 1, t= 0; j <= std::min(k, N); ++j) {
    s+= u64(f[N - j]) * inv[k - j];
    if(++t == 15) acc+= Z(s), s= 0, t= 0;
   }
   inv[k]= (-(acc + Z(s))).val();
  }
 }
 poly<Z> reduce(poly<Z> c) const {
  trim(c);
  if(int(c.size()) <= N) return c;
  if(N == 1) {  // 1 次式の法は Horner で
   const u32 M= Z::mod(), r= M - f[0];
   u64 x= 0;
   for(int i= int(c.size()) - 1; i >= 0; --i) x= (x * r + c[i].val()) % M;
   return poly<Z>{Z::raw(u32(x))};
  }
  const int dc= int(c.size()) - 1, L= dc - N + 1;
  std::vector<u32> cr(L), qr(L), qf(N);
  for(int i= 0; i < L; ++i) cr[i]= c[dc - i].val();
  convolve_internal::conv<Z>(cr.data(), L, inv.data(), std::min(L, int(inv.size())), qr.data(), L);
  std::reverse(qr.begin(), qr.end());
  convolve_internal::conv<Z>(qr.data(), L, f.data(), N + 1, qf.data(), N);
  poly<Z> r(N);
  const u32 M= Z::mod();
  for(int k= 0; k < N; ++k) {
   const u32 ck= c[k].val(), qk= qf[k];
   r[k]= Z::raw(ck >= qk ? ck - qk : ck + M - qk);
  }
  trim(r);
  return r;
 }
};
template <class Z> poly<Z> powmod(poly<Z> b, u64 e, const Mod<Z>& m) {
 poly<Z> r{Z(1)};
 b= m.reduce(std::move(b));
 while(e) {
  if(e & 1) r= m.reduce(mul(r, b));
  e>>= 1;
  if(e) b= m.reduce(mul(b, b));
 }
 return r;
}
struct Frob {
 int n= 0;
 std::vector<std::vector<u32>> q;  // x^{ip} mod m (M 未満)
};
template <class Z> Frob frob_matrix(const Mod<Z>& m) {
 Frob r;
 r.n= m.N;
 if(r.n == 0) return r;
 r.q.resize(r.n), r.q[0]= {1};
 if(r.n == 1) return r;
 const poly<Z> xp= powmod(poly<Z>{Z(), Z(1)}, Z::mod(), m);
 poly<Z> cur{Z(1)};
 for(int i= 1; i < r.n; ++i) {
  cur= m.reduce(mul(cur, xp));
  r.q[i].resize(cur.size());
  for(size_t j= 0; j < cur.size(); ++j) r.q[i][j]= cur[j].val();
 }
 return r;
}
// h^p mod m (h は m より次数が低い)。r[j] += Q[i][j] h[i] を、固定した掛ける数での足し掛け (AVX2) で取る。
template <class Z> poly<Z> frob(const poly<Z>& h, const Frob& Q) {
 if(Q.n == 0) return {};
 const u32 M= Z::mod();
 std::vector<u32> r(Q.n, 0);
 const int hs= int(std::min<size_t>(h.size(), std::size_t(Q.n)));
 for(int i= 0; i < hs; ++i) {
  const u32 x= h[i].val();
  if(!x) continue;
  const auto& row= Q.q[i];
  if(!row.empty()) polydiv_internal::add_mul(r.data(), row.data(), int(row.size()), x, M);
 }
 poly<Z> out(Q.n);
 for(int j= 0; j < Q.n; ++j) out[j]= Z::raw(r[j]);
 trim(out);
 return out;
}
struct Rng {
 u64 x= 88172645463325252ull;
 u64 operator()() { return x^= x << 7, x^= x >> 9; }
};
template <class Z> using Out= std::vector<std::pair<poly<Z>, int>>;
template <class Z> void edf(const poly<Z>& g, int d, int mult, Out<Z>& out, Rng& rng) {
 const int n= deg(g);
 if(n == d) return out.push_back({g, mult}), void();
 const Mod<Z> mod(g);
 const Frob Q= frob_matrix(mod);
 const u64 p= Z::mod();
 while(true) {
  poly<Z> a(n);
  for(auto& x: a) x= Z(rng() % p);
  trim(a);
  if(deg(a) <= 0) continue;
  poly<Z> b;
  if(p == 2) {
   poly<Z> t= a;
   b= a;
   for(int j= 1; j < d; ++j) {
    t= frob(t, Q);
    if(b.size() < t.size()) b.resize(t.size());
    for(size_t k= 0; k < t.size(); ++k) b[k]+= t[k];
   }
   trim(b);
  } else {
   poly<Z> t= a, pr= a;
   for(int j= 1; j < d; ++j) t= frob(t, Q), pr= mod.reduce(mul(pr, t));
   b= powmod(pr, (p - 1) / 2, mod);
   if(b.empty()) b.push_back(Z());
   b[0]-= Z(1), trim(b);
  }
  const poly<Z> h= poly_gcd(g, b);
  if(0 < deg(h) && deg(h) < n) {
   edf(h, d, mult, out, rng);
   edf(quo(g, h), d, mult, out, rng);
   return;
  }
 }
}
template <class Z> void factor_sqfree(const poly<Z>& s, int mult, Out<Z>& out, Rng& rng) {
 if(deg(s) == 1) return out.push_back({s, mult}), void();
 Mod<Z> mod(s);
 const Frob Q= frob_matrix(mod);
 poly<Z> cur= s, h{Z(), Z(1)};
 for(int d= 1; 2 * d <= deg(cur); ++d) {
  h= mod.reduce(frob(h, Q));
  poly<Z> t= h;
  if(t.size() < 2) t.resize(2);
  t[1]-= Z(1), trim(t);
  const poly<Z> g= poly_gcd(cur, t);
  if(deg(g) > 0) {
   edf(g, d, mult, out, rng);
   cur= quo(cur, g);
   if(deg(cur) <= 1) break;
   mod= Mod<Z>(cur, deg(s) - deg(cur) + 1);
   h= mod.reduce(std::move(h));
  }
 }
 if(deg(cur) > 0) out.push_back({cur, mult});
}
template <class Z> void sff(poly<Z> f, int mult, Out<Z>& out, Rng& rng) {
 if(deg(f) <= 0) return;
 const u64 p= Z::mod();
 const poly<Z> g= deriv(f);
 if(g.empty()) {  // f = h(x^p)
  poly<Z> h(deg(f) / p + 1);
  for(size_t i= 0; i < h.size(); ++i) h[i]= f[i * p];
  return sff(h, mult * int(p), out, rng);
 }
 poly<Z> c= poly_gcd(f, g), w= quo(f, c);
 for(int i= 1; deg(w) > 0; ++i) {
  const poly<Z> y= poly_gcd(w, c);
  poly<Z> fac= quo(w, y);
  if(deg(fac) > 0) monic(fac), factor_sqfree(fac, i * mult, out, rng);
  w= y, c= quo(c, y);
 }
 if(deg(c) > 0) {  // 残りは重複度が p の倍数の因子で、c = h(x^p)
  poly<Z> h(deg(c) / p + 1);
  for(size_t i= 0; i < h.size(); ++i) h[i]= c[i * p];
  monic(h);
  sff(h, mult * int(p), out, rng);
 }
}
}  // namespace polyfactor_internal

template <class Z> std::vector<std::pair<std::vector<Z>, int>> poly_factorize(std::vector<Z> f) {
 using namespace polyfactor_internal;
 trim(f);
 Out<Z> out;
 if(f.empty()) return out;
 monic(f);
 Rng rng;
 sff(f, 1, out, rng);
 return out;
}
