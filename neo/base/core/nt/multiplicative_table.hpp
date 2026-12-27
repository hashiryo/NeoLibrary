#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>
#include "neo/base/core/util/mmap_alloc.hpp"
// 最小素因数の表 (LeastPrimeFactorTable) と、それを使う小さい数の素因数分解、乗法的関数の表
// (multiplicative_table、completely_multiplicative_table、mobius_table、totient_table)。
// 表は添字 0 を使わず、1 <= n <= N の値 ret[n] を返す。ret[0] は T() (今の Library と同じ)。
// 2^15 個ずつの区画で、√N 以下の奇素数 p の冪 q = p^e の奇数倍に q の番号を書く。素数は大きい順、同じ素数の冪は小さい順に書くので、
// 最後に残るのは、最小素因数のいちばん大きい冪になる。値は f(m) = f(m / q) f(q) で、m / q は q の 2^32 を法とする逆元を掛けて
// 求める。印の無い欄は √N より大きい素数で、f を呼んで書いておき、番号 0 の q = 1 で同じ式を通す。分岐も割り算も無い。
// 偶数は 2^k m (m は奇数) の値を f(2^k) f(m) とする。
namespace multiplicative_table_internal {
using u32= unsigned;
constexpr int B= 1 << 15;  // 区画の長さ
struct Power {
 u32 inv;  // p^{-e} mod 2^32
 int p, e;
};
// √N 以下の奇素数の冪 (N 以下。POW が偽なら 1 乗だけ) での篩。next を呼ぶたびに、id に次の区画 [L, L + B) の奇数 L + 2j + 1 の
// 冪の番号を書く。√N より大きい素数と 1 の欄は 0。
template <bool POW> class OddSieve {
 std::vector<int> q, at;  // 冪と、次に書く欄
public:
 std::vector<Power> ps{{1, 1, 0}};  // 0 番は 1。番号の順に書く
 std::vector<std::uint16_t> id;
 explicit OddSieve(int N): id(std::min<long long>(B, (long long)N + 2) / 2) {
  int sq= int(std::sqrt(double(N)));
  while((long long)sq * sq > N) --sq;
  while((long long)(sq + 1) * (sq + 1) <= N) ++sq;
  std::vector<char> comp(sq + 1);
  for(int i= 3; (long long)i * i <= sq; i+= 2)
   if(!comp[i])
    for(int j= i * i; j <= sq; j+= 2 * i) comp[j]= 1;
  for(int p= sq - !(sq & 1); p >= 3; p-= 2)
   if(!comp[p]) {
    u32 v= p, w= 1;
    for(int k= 0; k < 4; ++k) v*= 2 - u32(p) * v;
    int e= 1;
    for(long long x= p; x <= N && (POW || e == 1); x*= p, ++e) q.push_back(int(x)), at.push_back(int(x / 2)), ps.push_back({w*= v, p, e});
   }
 }
 void next() {
  const int H= int(id.size());
  std::fill(id.begin(), id.end(), std::uint16_t(0));
  for(std::size_t i= 0; i < q.size(); ++i) {
   const int s= q[i];
   int j= at[i];
   for(; j < H; j+= s) id[j]= std::uint16_t(i + 1);
   at[i]= j - H;
  }
 }
};
template <class T> struct Item {
 u32 inv;
 T v;  // f(q)
};
// 区画 [L, L + 2h] の奇数 m の値を ret[m / q] f(q) で書く。√N より大きい素数と 1 の値は書いてあること。
template <class T> [[gnu::always_inline]] inline void odds(T* ret, int L, int h, const std::uint16_t* id, const Item<T>* it) {
 for(int j= 0; j < h; ++j) {
  const u32 m= u32(L + 2 * j + 1);
  const Item<T>& a= it[id[j]];
  ret[m]= ret[m * a.inv] * a.v;
 }
}
template <class T, bool POW, class F> std::vector<T> table(int N, const F& f) {
 std::vector<T> ret= alloc_internal::make_huge_reserved<T>(std::size_t(N) + 1);
 if(N < 1) return ret.resize(N + 1), ret;
 OddSieve<POW> s(N);
 std::vector<Item<T>> it(1, Item<T>{1, T(1)});
 for(std::size_t i= 1; i < s.ps.size(); ++i) it.push_back({s.ps[i].inv, T(f(s.ps[i].p, s.ps[i].e))});
 std::vector<T> two(1, T(1));  // f(2^k)
 for(int k= 1; N >> k && (POW || k == 1); ++k) two.push_back(T(f(2, k)));
 std::vector<int> big(s.id.size());
 for(int L= 0; L <= N; L+= B) {
  const int R= int(std::min<long long>((long long)N + 1, (long long)L + B)), h= (R - L) / 2;
  ret.resize(R), s.next();
  int c= 0;
  for(int j= 0; j < h; ++j) big[c]= L + 2 * j + 1, c+= !s.id[j];
  if(!L) ret[1]= T(1);
  for(int i= !L; i < c; ++i) ret[big[i]]= T(f(big[i], 1));
  odds(ret.data(), L, h, s.id.data(), it.data());
  if constexpr(POW) {
   for(int k= 1; k < 15 && (1 << k) < R - L; ++k)
    for(int n= L + (1 << k); n < R; n+= 2 << k) ret[n]= ret[n >> k] * two[k];
   if(L) ret[L]= ret[L >> __builtin_ctz(L)] * two[__builtin_ctz(L)];
  } else
   for(int n= std::max(L, 2); n < R; n+= 2) ret[n]= ret[n >> 1] * two[1];
  if(R > N) break;
 }
 return ret;
}
}  // namespace multiplicative_table_internal
// n (1 <= n <= N) の最小素因数の表。factorize は (素数, 指数) を素数の昇順に返す。
// operator[] は n の最小素因数 (n = 1 では 1) を返し、n が [1, N] の外なら assert で止まる。
struct LeastPrimeFactorTable {
 explicit LeastPrimeFactorTable(int N): n_(N) {
  multiplicative_table_internal::OddSieve<true> s(N);
  id_.reserve((std::size_t(N) + 1) / 2);
  for(std::size_t m= (std::size_t(N) + 1) / 2; m;) {
   const std::size_t h= std::min(m, s.id.size());
   s.next(), id_.insert(id_.end(), s.id.begin(), s.id.begin() + h), m-= h;
  }
  ps_= std::move(s.ps);
 }
 [[gnu::always_inline]] int operator[](int n) const {
  assert(1 <= n && n <= n_);
  if(!(n & 1)) return 2;
  const int i= id_[std::size_t(n) >> 1];
  return i ? ps_[i].p : n;
 }
 std::vector<std::pair<int, int>> factorize(int n) const {
  assert(1 <= n && n <= n_);
  std::vector<std::pair<int, int>> ret;
  if(int t= __builtin_ctz((unsigned)n); t) n>>= t, ret.emplace_back(2, t);
  while(n > 1) {
   const int i= id_[std::size_t(n) >> 1];
   if(!i) {
    ret.emplace_back(n, 1);
    break;
   }
   ret.emplace_back(ps_[i].p, ps_[i].e), n= int(unsigned(n) * ps_[i].inv);
  }
  return ret;
 }

 private:
 int n_;
 std::vector<std::uint16_t> id_;  // 奇数 2i + 1 の、最小素因数のいちばん大きい冪の番号。√N より大きい素数と 1 は 0
 std::vector<multiplicative_table_internal::Power> ps_;
};
// 乗法的関数 f(p, e) (p^e での値) の 0..N の表。ret[0] = T()、ret[1] = 1。
// f は N 以下の素数べきのうち、√N 以下の素数の冪と、√N より大きい素数について、1 回ずつ呼ぶ。合成数の値は積で作るので、f が重いとき
// (σ_k など) も、呼ぶ側が p^k のような表を持つ必要がない。
template <class T, class F> std::vector<T> multiplicative_table(int N, const F& f) { return multiplicative_table_internal::table<T, true>(N, f); }
// 完全乗法的関数 f(p) := f(p, 1) の 0..N の表。f(p^e) = f(p)^e として全 n に配る。ret[0] = T()、ret[1] = 1。
template <class T, class F> std::vector<T> completely_multiplicative_table(int N, const F& f) { return multiplicative_table_internal::table<T, false>(N, f); }
// メビウス関数 mu(n) の 0..N の表。ret[0] = T()、mu(1) = 1。
template <class T= int> std::vector<T> mobius_table(int N) {
 return multiplicative_table<T>(N, [](int, int e) { return e == 1 ? T(-1) : T(0); });
}
// トーシェント関数 phi(n) の 0..N の表。ret[0] = T()、phi(1) = 1。
// phi の値は N 以下なので、T (と途中の積) が N を表せる幅であれば桁あふれしない。
template <class T= int> std::vector<T> totient_table(int N) {
 return multiplicative_table<T>(N, [](int p, int e) {
  int q= p - 1;
  while(--e) q*= p;
  return T(q);
 });
}
