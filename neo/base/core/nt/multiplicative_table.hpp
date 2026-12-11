#pragma once
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
// 最小素因数の表 (LeastPrimeFactorTable) と、それを使う小さい数の素因数分解、乗法的関数の表
// (multiplicative_table, completely_multiplicative_table, mobius_table, totient_table)。
//
// 表は添字 0 を使わず、1 <= n <= N の値 ret[n] を返す。ret[0] は T() (今の Library と同じ)。
// 中の篩は奇数だけの線形篩で、奇数 n = 2i + 1 について、最小素因数 lpf[i]、その冪 ppow[i] = p^e、
// 指数 pexp[i]、p の冪で割った残り cof[i] = n / p^e を 1 回の走査で作る。どの合成数も 1 回だけ書き、
// 割り算を使わない。2 はどの表でも別に扱う。表は前から埋めるので、cof[n] と ppow[n] は n より小さい。
namespace multiplicative_table_internal {
// 奇数 2i+1 (1 <= 2i+1 <= N) の篩。lpf[0] = 1 は n = 1 の分。
struct Sieve {
 std::vector<int> lpf, ppow, cof;
 std::vector<unsigned char> pexp;
 std::vector<int> primes;  // 3 以上の素数
 explicit Sieve(int N): lpf((std::size_t(N) + 1) >> 1), ppow(lpf.size()), cof(lpf.size()), pexp(lpf.size()) {
  if(lpf.empty()) return;
  lpf[0]= cof[0]= ppow[0]= 1;
  const std::size_t m= lpf.size();
  const long long e= N;
  primes.reserve(std::size_t(N) / 8 + 16);
  for(std::size_t i= 1; i < m; ++i) {
   const int n= int(2 * i + 1);
   if(!lpf[i]) lpf[i]= ppow[i]= n, cof[i]= 1, pexp[i]= 1, primes.push_back(n);
   for(int p: primes) {
    const long long v= (long long)n * p;
    if(v > e) break;
    const std::size_t j= std::size_t(v) >> 1;
    lpf[j]= p;
    if(p == lpf[i]) {
     ppow[j]= ppow[i] * p, cof[j]= cof[i], pexp[j]= (unsigned char)(pexp[i] + 1);
     break;
    }
    ppow[j]= p, cof[j]= n, pexp[j]= 1;
   }
  }
 }
};
}  // namespace multiplicative_table_internal
// n (1 <= n <= N) の最小素因数の表。factorize は (素数, 指数) を素数の昇順に返す。
// operator[] は n の最小素因数 (n = 1 では 1) を返し、n が [1, N] の外なら assert で止まる。
struct LeastPrimeFactorTable {
 explicit LeastPrimeFactorTable(int N): n_(N), sieve_(N) {}
 [[gnu::always_inline]] int operator[](int n) const {
  assert(1 <= n && n <= n_);
  return n & 1 ? sieve_.lpf[std::size_t(n) >> 1] : 2;
 }
 std::vector<std::pair<int, int>> factorize(int n) const {
  assert(1 <= n && n <= n_);
  std::vector<std::pair<int, int>> ret;
  if(int t= __builtin_ctz((unsigned)n); t) n>>= t, ret.emplace_back(2, t);
  while(n > 1) {
   const std::size_t i= std::size_t(n) >> 1;
   ret.emplace_back(sieve_.lpf[i], int(sieve_.pexp[i]));
   n= sieve_.cof[i];
  }
  return ret;
 }

 private:
 int n_;
 multiplicative_table_internal::Sieve sieve_;
};
// 乗法的関数 f(p, e) (p^e での値) の 0..N の表。ret[0] = T()、ret[1] = 1。
// f は素数べきごとに 1 回だけ呼ぶ (f の呼び出しは π(N) + O(log N) 回)。合成数 n = p^e m の値は、先に埋まっている
// ret[p^e] と ret[m] の積で作る。f が重いとき (σ_k など) も、呼ぶ側が p^k のような表を持つ必要がない。
template <class T, class F> std::vector<T> multiplicative_table(int N, const F& f) {
 std::vector<T> ret(std::size_t(N) + 1);
 if(N < 1) return ret;
 ret[1]= T(1);
 const multiplicative_table_internal::Sieve s(N);
 for(std::size_t i= 1; i < s.lpf.size(); ++i) {
  const int n= int(2 * i + 1);
  if(s.lpf[i] == n) ret[n]= f(n, 1);
  else if(s.cof[i] == 1) ret[n]= f(s.lpf[i], int(s.pexp[i]));
  else ret[n]= ret[s.cof[i]] * ret[s.ppow[i]];
 }
 if(N >= 2)
  for(int n= 2; n <= N; n+= 2) {
   const int t= __builtin_ctz((unsigned)n);
   ret[n]= n & (n - 1) ? ret[n & -n] * ret[n >> t] : f(2, t);
  }
 return ret;
}
// 完全乗法的関数 f(p) := f(p, 1) の 0..N の表。f(p^e) = f(p)^e として全 n に配る。
// ret[0] = T()、ret[1] = 1。
template <class T, class F> std::vector<T> completely_multiplicative_table(int N, const F& f) {
 std::vector<T> ret(std::size_t(N) + 1);
 if(N < 1) return ret;
 ret[1]= T(1);
 const multiplicative_table_internal::Sieve s(N);
 for(std::size_t i= 1; i < s.lpf.size(); ++i) {
  const int n= int(2 * i + 1);
  if(s.lpf[i] == n) ret[n]= f(n, 1);
  else if(s.cof[i] == 1) {  // n = p^e (e >= 2)
   const T b= f(s.lpf[i], 1);
   T pw= b;
   for(int e= 1; e < int(s.pexp[i]); ++e) pw*= b;
   ret[n]= pw;
  } else ret[n]= ret[s.cof[i]] * ret[s.ppow[i]];
 }
 if(N >= 2) {
  const T b= ret[2]= f(2, 1);
  for(int n= 4; n <= N; n+= 2) ret[n]= b * ret[n >> 1];
 }
 return ret;
}
// メビウス関数 mu(n) の 0..N の表。ret[0] = T()、mu(1) = 1。
template <class T= int> std::vector<T> mobius_table(int N) {
 std::vector<T> ret(std::size_t(N) + 1);
 if(N < 1) return ret;
 ret[1]= T(1);
 std::vector<int> lpf((std::size_t(N) + 1) >> 1);
 std::vector<int> ps;
 ps.reserve(std::size_t(N) / 8 + 16);
 const long long e= N;
 for(std::size_t i= 1; i < lpf.size(); ++i) {
  const int n= int(2 * i + 1);
  if(!lpf[i]) lpf[i]= n, ps.push_back(n), ret[n]= T(-1);
  for(int p: ps) {
   const long long v= (long long)n * p;
   if(v > e) break;
   lpf[std::size_t(v) >> 1]= p;
   if(p == lpf[i]) break;  // p^2 | v なので mu(v) = 0 (ret は T() のまま)
   ret[std::size_t(v)]= -ret[n];
  }
 }
 for(int n= 2; n <= N; n+= 4) ret[n]= -ret[n >> 1];
 return ret;
}
// トーシェント関数 phi(n) の 0..N の表。ret[0] = T()、phi(1) = 1。
// phi の値は N 以下なので、T (と途中の積) が N を表せる幅であれば桁あふれしない。
template <class T= int> std::vector<T> totient_table(int N) {
 std::vector<T> ret(std::size_t(N) + 1);
 if(N < 1) return ret;
 ret[1]= T(1);
 std::vector<int> lpf((std::size_t(N) + 1) >> 1);
 std::vector<int> ps;
 ps.reserve(std::size_t(N) / 8 + 16);
 const long long e= N;
 for(std::size_t i= 1; i < lpf.size(); ++i) {
  const int n= int(2 * i + 1);
  if(!lpf[i]) lpf[i]= n, ps.push_back(n), ret[n]= T(n - 1);
  for(int p: ps) {
   const long long v= (long long)n * p;
   if(v > e) break;
   lpf[std::size_t(v) >> 1]= p;
   if(p == lpf[i]) {
    ret[std::size_t(v)]= ret[n] * T(p);
    break;
   }
   ret[std::size_t(v)]= ret[n] * T(p - 1);
  }
 }
 for(int n= 2; n <= N; n+= 4) ret[n]= ret[n >> 1];
 for(int n= 4; n <= N; n+= 4) ret[n]= ret[n >> 1] * T(2);
 return ret;
}
