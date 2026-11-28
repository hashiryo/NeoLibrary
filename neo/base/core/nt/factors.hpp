#pragma once
#include <array>

#include <utility>
#include "neo/base/core/nt/gcd.hpp"
#include "neo/base/core/nt/inv_gcd.hpp"
#include "neo/base/core/nt/is_prime.hpp"
// n (0 <= n < 2^64) の素因数分解を (素数, 指数) の組で、素数の昇順に固定長の配列へ入れる constexpr の型。
//   constexpr Factors f(2 * 2 * 3 * 5);  // (2, 2)、(3, 1)、(5, 1)
//   for (auto [p, e]: f) ...
// 97 までで試し割りしてから、残りの合成数から因数を Pollard rho (Brent、批の gcd) で 1 つずつ見つける。
// 今の Library の Factors と同じ算法で、定数評価でも使える。素数の判定は neo の is_prime (BPSW)。
// 64 bit の数の素因数は 15 個までなので、組は 16 個で足りる。
// 実行時に 64 bit の数で大きい素因数が残る場合は、ECM を持つ algo の factorize のほうが速い。
namespace factors_internal {
using u64= unsigned long long;
using u128= unsigned __int128;
// 奇数の n を法とする Montgomery。値は n 未満で持ち、mul の結果も n 未満に直す。
struct Mont {
 u64 n, ninv, r1, r2;  // ninv = n^{-1} mod 2^64、r1 = 2^64 mod n、r2 = 2^128 mod n
 static constexpr u64 rmod(u64 n) {
  u64 r= ~0ull % n + 1;
  return r == n ? 0 : r;
 }
 constexpr explicit Mont(u64 n_): n(n_), ninv(inv_gcd_internal::inv64(n_)), r1(rmod(n_)), r2(u128(rmod(n_)) * rmod(n_) % n_) {}
 [[gnu::always_inline]] constexpr u64 mul(u64 a, u64 b) const {
  const u128 t= (u128)a * b;
  const u64 hi= u64(t >> 64), lo= u64(t);
  const u64 mhi= u64((u128)(lo * ninv) * n >> 64);
  const u128 r= (u128)hi + n - mhi;
  return u64(r >= n ? r - n : r);
 }
 // a, b < n。n > 2^63 でも桁あふれで正しく動く。
 [[gnu::always_inline]] constexpr u64 add(u64 a, u64 b) const {
  u64 s= a + b;
  return s < a || s >= n ? s - n : s;
 }
 [[gnu::always_inline]] constexpr u64 sub(u64 a, u64 b) const { return a >= b ? a - b : a + n - b; }
 // x を Montgomery の表現に直す。
 constexpr u64 to(u64 x) const { return mul(x % n, r2); }
 // その逆。
 constexpr u64 from(u64 a) const { return mul(a, 1); }
};
// n の自明でない因数を 1 つ返す。c は列を変えるための定数 (Montgomery の表現に足すので、
// 実際の多項式は x^2 + c R^{-1} になるが、0 でなければ何でもよい)。
constexpr u64 rho(u64 n, u64 c) {
 const Mont md(n);
 const u64 m= 1ull << ((63 - __builtin_clzll(n)) / 5);
 u64 x= 1, y= md.to(2), z= 1, q= md.to(1), g= 1;
 auto f= [&md, c](u64 v) { return md.add(md.mul(v, v), c); };
 for(u64 r= 1, i= 0; g == 1; r<<= 1) {
  for(x= y, i= r; i--;) y= f(y);
  for(u64 k= 0; k < r && g == 1; g= gcd(md.from(q), n), k+= m) {
   const u64 mm= m < r - k ? m : r - k;
   for(z= y, i= mm; i--;) y= f(y), q= md.mul(q, md.sub(y, x));
  }
 }
 if(g == n)
  do {
   z= f(z), g= gcd(md.from(md.sub(z, x)), n);
  } while(g == 1);
 return g;
}
// n > 1 の因数を 1 つ返す (素数なら n 自身)。c を変えて 100 回試す。
constexpr u64 find_prime_factor(u64 n) {
 if(is_prime(n)) return n;
 for(u64 i= 100; i--;)
  if(n= rho(n, i + 1); is_prime(n)) return n;
 return 0;  // n < 2^64 では起きない
}
// 素数べき 1 つぶんの λ を l に lcm で足す。2^e は e <= 3 なら φ = 2^(e-1)、e >= 4 なら λ = 2^(e-2)、
// 奇数の素数べきでは φ = p^(e-1) (p - 1)。
constexpr void merge_lambda(u64& l, u64 p, int e) {
 u64 t= p - 1;
 const int ex= e - (p == 2 && e > 3 ? 1 : 0);
 for(int i= 1; i < ex; ++i) t*= p;
 l= l / gcd(l, t) * t;
}
constexpr int CAP= 16;
}
// 素因数分解。(素数, 指数) を素数の昇順に、最大 16 組。
struct Factors {
 constexpr Factors()= default;
 constexpr explicit Factors(unsigned long long n) { init(n); }
 constexpr int size() const { return size_; }
 constexpr std::pair<unsigned long long, int> operator[](int i) const { return dat[i]; }
 constexpr const std::pair<unsigned long long, int>* begin() const { return dat; }
 constexpr const std::pair<unsigned long long, int>* end() const { return dat + size_; }
private:
 using u64= unsigned long long;
 std::pair<u64, int> dat[factors_internal::CAP]{};
 int size_= 0;
 constexpr void init(u64 n) {
  for(u64 p= 2; p < 98 && p * p <= n; ++p) {
   if(n % p) continue;
   dat[size_].first= p, dat[size_].second= 0;
   for(; n % p == 0; n/= p) ++dat[size_].second;
   ++size_;
  }
  while(n > 1) {
   const u64 p= factors_internal::find_prime_factor(n);
   if(!p) break;  // 100 回落ちるのは n < 2^64 では起きない (保険)
   dat[size_].first= p, dat[size_].second= 0;
   for(; n % p == 0; n/= p) ++dat[size_].second;
   ++size_;
  }
  // rho が見つける順は素数の順でないので、最後に並べ替える。
  for(int i= 1; i < size_; ++i)
   for(int j= i; j > 0 && dat[j - 1].first > dat[j].first; --j) std::swap(dat[j - 1], dat[j]);
 }
};
// n (>= 1) の φ(n)。
constexpr unsigned long long totient(const Factors& f) {
 unsigned long long r= 1;
 for(auto [p, e]: f) {
  r*= p - 1;
  for(int i= 1; i < e; ++i) r*= p;
 }
 return r;
}
constexpr unsigned long long totient(unsigned long long n) { return totient(Factors(n)); }
// m の λ のような値。2^e は e <= 3 なら φ、e >= 4 なら λ、奇数の素数べきでは φ とし、素数べきごとの値を
// lcm で束ねる。テトレーションの指数の法と、指数をこの値で持つ modint の法に使う。
// L(m) >= log2(m) なので、底と法が互いに素でなくても、指数が L 以上なら a^E mod m は E mod L で決まる。
constexpr unsigned long long lambda_like(unsigned long long m) {
 unsigned long long l= 1;
 for(auto [p, e]: Factors(m)) factors_internal::merge_lambda(l, p, e);
 return l;
}
