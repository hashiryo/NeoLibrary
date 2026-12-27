#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <vector>
// 数列 f の Dirichlet 級数の型。F(n) = sum_{i <= n} f(i) を、n <= K は全部の位置に、n > K は floor(N/n) が同じになる
// 位置だけ持ち、Dirichlet 畳み込み (積)、その商 (逆元との積)、冪、スカラー倍を Θ(N^{2/3} log^{1/3} N) ほどで行う。
//   K = max(ceil((N / log2 N)^{2/3}), floor(sqrt N) + 1)、L = ceil(N / K)
// として、f(i) は 1 <= i <= K を x[i] に、F(n) は n <= K を X[n]、n > K を X[K + floor(N/n)] に置く。位置の持ち方は
// neo/base/core/nt/quotient.hpp の CumSumQuotient に揃えていて、floor(N/i) を double の割り算で取るため N < 2^53 が前提。
//   DirichletSeries<T> s(N);         // 0 の級数
//   DirichletSeries<T> s(N, true);  // 単位元 (f(1) = 1、ほかの f(n) = 0)
//   DirichletSeries<T> s(N, sum);   // F(n) を返す関数から作る (f(n) = F(n) - F(n-1) を x に詰める)
//   s(i) は f(i) (i <= K だけ)、s.sum(n) は F(n) (n は 1 <= n <= N で、n <= K か n = floor(N/j) の形の位置)、
//   s.sum() は F(N)。s + t、s - t、s * t (畳み込み)、s / t (商)、s.square()、s.pow(M)、スカラーとの四則、単項 -。
// T は +、-、*、/ と 0、1 からの構成を持つ型。1 / r が 0 になる型 (整数など) では、スカラーでの割り算は座標ごとの
// 割り算になる (冪の剰余は取らない)。ZMod のような体では逆元を掛ける。
template <class T> struct DirichletSeries {
 using Self= DirichletSeries;
 using u64= unsigned long long;
 u64 N;
 std::size_t K, L;
 std::vector<T> x;  // f(i)、i <= K
 std::vector<T> X;  // F(n)、n <= K は X[n]、それより上は X[K + floor(N/n)]
 DirichletSeries(u64 N_, bool unit= false)
  : N(N_),
    K(N_ > 1 ? std::size_t(std::max(std::ceil(std::pow((double)N_ / std::log2(N_), 2. / 3)), std::sqrt(N_) + 1)) : 1),
    L((N_ - 1 + K) / K),
    x(K + 1),
    X(K + L + 1) {
  assert(N_ > 0);
  if(unit) x[1]= T(1), std::fill(X.begin(), X.end(), T(1));
 }
 template <class F, typename= std::enable_if_t<std::is_invocable_r_v<T, F, u64>>>
 DirichletSeries(u64 N_, const F& sum_): DirichletSeries(N_) {
  for(std::size_t i= 1; i <= K; ++i) X[i]= sum_(i);
  for(std::size_t i= 1; i <= L; ++i) X[K + i]= sum_((u64)((double)N_ / i));
  for(std::size_t i= K; i; --i) x[i]= X[i] - X[i - 1];
 }
 [[gnu::always_inline]] T sum() const { return X[K + 1]; }
 [[gnu::always_inline]] T sum(u64 n) const { return n > K ? X[K + (u64)((double)N / n)] : X[n]; }
 // f(n)。f を 1 つずつ持つのは n <= K だけなので、それより大きい n は受け付けない (F は sum(n) で引く)。
 [[gnu::always_inline]] T operator()(u64 n) const {
  assert(n <= K);
  return x[n];
 }
 Self operator-() const {
  Self ret(N);
  for(std::size_t i= 0; i < x.size(); ++i) ret.x[i]= -x[i];
  for(std::size_t i= 0; i < X.size(); ++i) ret.X[i]= -X[i];
  return ret;
 }
 Self& operator+=(T r) {
  x[1]+= r;
  for(auto& v: X) v+= r;
  return *this;
 }
 Self& operator-=(T r) {
  x[1]-= r;
  for(auto& v: X) v-= r;
  return *this;
 }
 Self& operator*=(T r) {
  for(auto& v: x) v*= r;
  for(auto& v: X) v*= r;
  return *this;
 }
 Self& operator/=(T r) {
  if(T iv= T(1) / r; iv == T()) {
   for(auto& v: x) v/= r;
   for(auto& v: X) v/= r;
  } else {
   for(auto& v: x) v*= iv;
   for(auto& v: X) v*= iv;
  }
  return *this;
 }
 Self& operator+=(const Self& r) {
  assert(N == r.N), assert(K == r.K), assert(L == r.L);
  for(std::size_t i= 0; i < x.size(); ++i) x[i]+= r.x[i];
  for(std::size_t i= 0; i < X.size(); ++i) X[i]+= r.X[i];
  return *this;
 }
 Self& operator-=(const Self& r) {
  assert(N == r.N), assert(K == r.K), assert(L == r.L);
  for(std::size_t i= 0; i < x.size(); ++i) x[i]-= r.x[i];
  for(std::size_t i= 0; i < X.size(); ++i) X[i]-= r.X[i];
  return *this;
 }
 Self operator+(T r) const {
  Self ret= *this;
  ret+= r;
  return ret;
 }
 Self operator-(T r) const {
  Self ret= *this;
  ret-= r;
  return ret;
 }
 Self operator*(T r) const {
  Self ret= *this;
  ret*= r;
  return ret;
 }
 Self operator/(T r) const {
  Self ret= *this;
  ret/= r;
  return ret;
 }
 Self operator+(const Self& r) const {
  Self ret= *this;
  ret+= r;
  return ret;
 }
 Self operator-(const Self& r) const {
  Self ret= *this;
  ret-= r;
  return ret;
 }
 friend Self operator+(T l, Self r) {
  r+= l;
  return r;
 }
 friend Self operator-(T l, Self r) {
  r.x[1]-= l;
  for(auto& v: r.X) v-= l;
  for(auto& v: r.x) v= -v;
  for(auto& v: r.X) v= -v;
  return r;
 }
 friend Self operator*(T l, const Self& r) { return r * l; }
 friend Self operator/(T l, const Self& r) { return (Self(r.N, true)/= r)*= l; }
 // Dirichlet 畳み込み。i, j <= K の組は x に直に足し、それより大きい位置は双曲線の方法 (i <= sqrt(n) の和と
 // j <= sqrt(n) の和から sqrt(n) の重なりを引く) で求める。
 Self operator*(const Self& r) const {
  assert(N == r.N), assert(K == r.K), assert(L == r.L);
  Self ret(N);
  u64 n;
  for(std::size_t i= K, j; i; --i)
   for(j= K / i; j; --j) ret.x[i * j]+= x[i] * r.x[j];
  for(std::size_t l= L, m, i; l; ret.X[K + l--]-= sum(m) * r.sum(m))
   for(i= m= std::sqrt(n= (u64)((double)N / l)); i; --i) ret.X[K + l]+= x[i] * r.sum((u64)((double)n / i)) + r.x[i] * sum((u64)((double)n / i));
  for(std::size_t i= 1; i <= K; ++i) ret.X[i]= ret.X[i - 1] + ret.x[i];
  return ret;
 }
 Self operator/(const Self& r) const {
  Self ret= *this;
  ret/= r;
  return ret;
 }
 Self& operator*=(const Self& r) {
  *this= *this * r;
  return *this;
 }
 // 商。i <= K の f は小さい順に g(1) で割って、それまでの商との畳み込みを引く。n > K の位置は
 // H(n) = (F(n) - Σ_{i >= 2} H(floor(n/i)) g(i)) / g(1) を、l の大きい順 (n の小さい順) に計算する。
 Self& operator/=(const Self& r) {
  assert(N == r.N), assert(K == r.K), assert(L == r.L);
  for(std::size_t i= 1, j, ed; i <= K; ++i)
   for(x[i]/= r.x[1], j= 2, ed= K / i; j <= ed; ++j) x[i * j]-= x[i] * r.x[j];
  X[1]= x[1];
  for(std::size_t i= 2; i <= K; ++i) X[i]= X[i - 1] + x[i];
  u64 n;
  for(std::size_t l= L, m; l; X[K + l--]/= r.x[1])
   for(m= std::sqrt(n= (u64)((double)N / l)), X[K + l]+= r.sum(m) * sum(m) - x[1] * r.sum(n); m > 1;)
    X[K + l]-= r.x[m] * sum((u64)((double)n / m)) + x[m] * r.sum((u64)((double)n / m)), --m;
  return *this;
 }
 Self square() const {
  Self ret(N);
  std::size_t i, j, l= std::sqrt(K);
  u64 n;
  T tmp;
  for(i= l; i; --i)
   for(j= K / i; j > i; --j) ret.x[i * j]+= x[i] * x[j];
  for(auto& v: ret.x) v+= v;
  for(i= l; i; --i) ret.x[i * i]+= x[i] * x[i];
  for(l= L; l; ret.X[K + l]+= ret.X[K + l], ret.X[K + l--]-= tmp * tmp)
   for(tmp= sum(i= std::sqrt(n= (u64)((double)N / l))); i; --i) ret.X[K + l]+= x[i] * sum((u64)((double)n / i));
  for(std::size_t i= 1; i <= K; ++i) ret.X[i]= ret.X[i - 1] + ret.x[i];
  return ret;
 }
 // M 重の Dirichlet 畳み込み (M = 0 なら単位元)。M < sqrt(N) なら単位元から 2 乗で作る。そうでなければ f = a + g (a = f(1)、g(1) = 0)
 // と分け、f^M = Σ_{k < n} C(M,k) a^{M-k} g^k (n は 2^n > N となる最小の n) を、g^k を小さい順に掛けて足す。
 Self pow(u64 M) const {
  if(!M) return Self(N, true);
  if(N / M > M) {
   Self ret(N, true), b(*this);
   for(;; b= b.square()) {
    if(M & 1) ret*= b;
    if(!(M>>= 1)) return ret;
   }
  }
  std::size_t n= 0, m, i, l, p= 2;
  u64 e, j;
  while(n <= M && (u64(1) << n) <= N) ++n;
  T pw[65]= {T(1)}, b= x[1], tmp;
  for(e= M - n + 1;; b*= b) {
   if(e & 1) pw[0]*= b;
   if(!(e>>= 1)) break;
  }
  for(m= 1; m < n; ++m) pw[m]= pw[m - 1] * x[1];
  Self ret(*this);
  for(auto& v: ret.X) v-= x[1];
  std::vector<T> D(ret.X), E(D.begin(), D.begin() + K + 1), Y(D.begin() + K, D.begin() + K + L + 1), y= x, z(K + 1), Z(L + 1);
  auto A= [&](u64 n_) { return n_ > K ? D[K + (u64)((double)N / n_)] : D[n_]; };
  auto B= [&](u64 n_) { return n_ > K ? Y[(u64)((double)N / n_)] : E[n_]; };
  tmp= n > 1 ? pw[n - 2] * M : T();
  for(l= L; l; --l) ret.X[K + l]*= tmp;
  for(i= 2; i <= K; ++i) ret.x[i]*= tmp;
  ret.x[1]= pw[n - 1];
  for(l= L; l; --l) ret.X[K + l]+= ret.x[1];
  for(m= 1, b= M, l= std::min<std::size_t>(L, std::size_t((double)N / p) / 2); m + 1 < n;) {
   b*= M - m, b/= ++m, tmp= b * pw[n - 1 - m];
   for(; l; ret.X[K + l]+= Z[l] * tmp, --l) {
    for(i= j= std::sqrt(e= (u64)((double)N / l)); i >= p; --i) Z[l]+= y[i] * A((u64)((double)e / i));
    for(i= std::min(j, e / p); i >= 2; --i) Z[l]+= x[i] * B((u64)((double)e / i));
    if(j >= p) Z[l]-= A(j) * B(j);
   }
   for(i= K; i >= p; --i)
    for(l= K / i; l >= 2; --l) z[i * l]+= y[i] * x[l];
   for(i= p= std::size_t(1) << m; i <= K; ++i) ret.x[i]+= z[i] * tmp;
   if(m + 1 == n) break;
   l= std::min<std::size_t>(L, std::size_t((double)N / p) / 2);
   y.swap(z), Y.swap(Z);
   std::fill_n(Z.begin() + 1, l, T());
   if(p * 2 <= K) std::fill(z.begin() + p * 2, z.end(), T());
   if(p <= K)
    for(E[p]= y[p], i= p + 1; i <= K; ++i) E[i]= E[i - 1] + y[i];
  }
  ret.X[0]= T();
  for(std::size_t i= 1; i <= K; ++i) ret.X[i]= ret.X[i - 1] + ret.x[i];
  return ret;
 }
};
// 1 (n によらず 1)、zeta(s)。O(K + L)
template <class T> DirichletSeries<T> get_1(unsigned long long N) {
 DirichletSeries<T> ret(N);
 for(std::size_t i= ret.L; i; --i) ret.X[ret.K + i]= (unsigned long long)((double)N / i);
 std::fill(ret.x.begin() + 1, ret.x.end(), T(1));
 for(std::size_t i= 0; i <= ret.K; ++i) ret.X[i]= T(i);
 return ret;
}
// Mobius、1/zeta(s)。O(N^{2/3} log^{1/3} N)
template <class T> DirichletSeries<T> get_mu(unsigned long long N) {
 DirichletSeries<T> ret(N, true);
 ret/= get_1<T>(N);
 return ret;
}
// n、zeta(s-1)。O(K + L)
template <class T> DirichletSeries<T> get_Id(unsigned long long N) {
 DirichletSeries<T> ret(N);
 unsigned __int128 a;
 for(std::size_t l= ret.L; l; --l) a= (unsigned long long)((double)N / l), ret.X[ret.K + l]= (a * (a + 1)) >> 1;
 for(std::size_t i= 0; i < ret.x.size(); ++i) ret.x[i]= T(i);
 for(std::size_t i= 1; i <= ret.K; ++i) ret.X[i]= ret.X[i - 1] + ret.x[i];
 return ret;
}
// n^2、zeta(s-2)。O(K + L)
template <class T> DirichletSeries<T> get_Id2(unsigned long long N) {
 DirichletSeries<T> ret(N);
 unsigned __int128 a, b, c;
 for(std::size_t l= ret.L; l; --l)
  a= (unsigned long long)((double)N / l), b= (a * (a + 1)) >> 1, c= a + a + 1, ret.X[ret.K + l]= c % 3 == 0 ? T(c / 3) * b : T(b / 3) * c;
 for(unsigned long long i= ret.K; i; --i) ret.x[i]= T(i * i);
 for(std::size_t i= 1; i <= ret.K; ++i) ret.X[i]= ret.X[i - 1] + ret.x[i];
 return ret;
}
// 約数の個数、zeta(s)zeta(s-1)。O(N^{2/3} log^{1/3} N)
template <class T> DirichletSeries<T> get_d(unsigned long long N) { return get_1<T>(N).square(); }
// 約数の和、zeta(s)zeta(s-2)。O(N^{2/3} log^{1/3} N)
template <class T> DirichletSeries<T> get_sigma(unsigned long long N) { return get_1<T>(N) * get_Id<T>(N); }
// Euler のトーシェント、zeta(s-1)/zeta(s)。O(N^{2/3} log^{1/3} N)
template <class T> DirichletSeries<T> get_phi(unsigned long long N) {
 DirichletSeries<T> ret= get_Id<T>(N);
 ret/= get_1<T>(N);
 return ret;
}
// zeta(2s) (n が平方数のとき 1)。O(K + L)
template <class T> DirichletSeries<T> get_1sq(unsigned long long N) {
 DirichletSeries<T> ret(N);
 for(std::size_t i= 1; i * i <= ret.K; ++i) ret.x[i * i]= T(1);
 for(std::size_t i= 1; i <= ret.K; ++i) ret.X[i]= ret.X[i - 1] + ret.x[i];
 for(std::size_t l= ret.L; l; --l) ret.X[ret.K + l]= (unsigned long long)std::sqrt((double)N / l);
 return ret;
}
// Liouville、zeta(2s)/zeta(s)。O(N^{2/3} log^{1/3} N)
template <class T> DirichletSeries<T> get_lambda(unsigned long long N) {
 DirichletSeries<T> ret= get_1sq<T>(N);
 ret/= get_1<T>(N);
 return ret;
}
// 無平方数 (n が平方因子を持たないとき 1)、zeta(s)/zeta(2s)。O(N^{2/3} log^{1/3} N)
template <class T> DirichletSeries<T> get_absmu(unsigned long long N) {
 DirichletSeries<T> ret= get_1<T>(N);
 ret/= get_1sq<T>(N);
 return ret;
}
