#pragma once
#include <cassert>
#include <cstdint>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>

#include "neo/base/core/nt/factors.hpp"
// N の約数で添字を引く配列。約数を素因数の積み上げの順に並べて持ち、素因数ごとのゼータ変換とメビウス変換を
// 約数の個数 × 素因数の個数の時間で行う。
//   ArrayOnDivisors<Int, T> a(N);           // N を素因数分解して作る (Factors(N))
//   ArrayOnDivisors<Int, T> a(N, factors);  // 分解済みの Factors を受ける
//   a[d]: 約数 d の値。a.size(): 約数の個数。範囲 for は (約数, 値) の組を並びの順に回す。
//   a.divisor_zeta():   g(n) = sum_{m | n} a(m) に置き換える
//   a.divisor_mobius(): a(n) = sum_{m | n} h(m) となる h に置き換える
//   a.multiple_zeta():  g(n) = sum_{n | m} a(m) に置き換える
//   a.multiple_mobius(): a(n) = sum_{n | m} h(m) となる h に置き換える
//   演算を渡す版 (add(a, b) が a += b、sub(a, b) が a -= b の働き) は、T に += と -= が無いとき用。
//   a.set_multiplicative(f): 乗法的関数の値 f(p, e) を全約数に配る (a[1] = 1 から)。a.set_totient()、a.set_mobius()。
// 今の Library の number_theory/ArrayOnDivisors.hpp と同じ口で、素因数は neo の Factors から受ける。
// 演算を渡す版は、引数なしの版と同じ向き (ゼータは積み上げ、メビウスは元の値から引く) で回す。
namespace array_on_divisors_internal {
// 約数を、素因数の積み上げの順に列挙する (先頭は 1)。素因数を 1 つ足すたび、それまでの並びの後ろに
// p 倍、p^2 倍、…、p^e 倍を順に並べる。i を (e + 1) 進法の桁と見ると、桁 s の位置が p^s 倍になる。
template <class Uint> std::vector<Uint> enumerate_divisors(const Factors& f) {
 int k= 1;
 for(auto [p, e]: f) k*= e + 1;
 std::vector<Uint> ret(k, 1);
 k= 1;
 for(auto [p, e]: f) {
  const int sz= k;
  for(Uint pw= 1; pw*= p, e--;)
   for(int j= 0; j < sz;) ret[k++]= ret[j++] * pw;
 }
 return ret;
}
}  // namespace array_on_divisors_internal
template <class Int, class T> struct ArrayOnDivisors {
 using Hint= std::conditional_t<sizeof(Int) == 8, unsigned, std::uint16_t>;
 Int n= 0;
 std::uint8_t shift= 0;
 std::vector<Hint> os, id;
 std::vector<std::pair<Int, T>> dat;
 // 約数の番号を、掛け算の上位ビットでバケットに分ける。バケットの数は約数の個数の 2〜4 倍。
 [[gnu::always_inline]] Hint bucket_of(std::uint64_t i) const { return (i * 11995408973635179863ULL) >> shift; }
public:
 Factors factors;
 ArrayOnDivisors()= default;
 template <class Uint> ArrayOnDivisors(Int N, const Factors& facts, const std::vector<Uint>& divisors)
  : n(N), shift(std::uint8_t(__builtin_clzll(divisors.size()) - 1)), os((std::size_t(1) << (64 - shift)) + 1), id(divisors.size()), dat(divisors.size()), factors(facts) {
  static_assert(std::is_integral_v<Uint>, "Uint must be integral");
  const int m= int(divisors.size());
  int i= 0;
  for(; i < m; ++i) ++os[bucket_of(dat[i].first= divisors[i])];
  for(std::partial_sum(os.begin(), os.end(), os.begin()); i--;) id[--os[bucket_of(divisors[i])]]= i;
 }
 ArrayOnDivisors(Int N, const Factors& facts): ArrayOnDivisors(N, facts, array_on_divisors_internal::enumerate_divisors<unsigned long long>(facts)) {}
 explicit ArrayOnDivisors(Int N): ArrayOnDivisors(N, Factors(N)) {}
 [[gnu::always_inline]] T& operator[](Int i) {
  assert(i && n % i == 0);
  const Hint a= bucket_of(i);
  for(unsigned j= os[a]; j < os[a + 1]; ++j)
   if(auto& [d, v]= dat[id[j]]; d == i) return v;
  assert(0);
  __builtin_unreachable();
 }
 [[gnu::always_inline]] const T& operator[](Int i) const {
  assert(i && n % i == 0);
  const Hint a= bucket_of(i);
  for(unsigned j= os[a]; j < os[a + 1]; ++j)
   if(auto& [d, v]= dat[id[j]]; d == i) return v;
  assert(0);
  __builtin_unreachable();
 }
 int size() const { return int(dat.size()); }
 auto begin() { return dat.begin(); }
 auto begin() const { return dat.begin(); }
 auto end() { return dat.begin() + os.back(); }
 auto end() const { return dat.begin() + os.back(); }
 // 素因数ごとの段 a = k (e + 1) ごとに、k ずれた 2 つの値 (添字 j と j - k) を演算する。
 // ゼータは積み上げる向き (小さいほうから)、メビウスは元の値から引く向きで回す。
#define ARRAY_ON_DIVISORS_UP for(int j= k; j < a; ++j)
#define ARRAY_ON_DIVISORS_DWN for(int j= a; j-- > k;)
#define ARRAY_ON_DIVISORS_STEP(loop, body) \
 int k= 1; \
 for(auto [p, e]: factors) { \
  const int a= k * (e + 1), d= int(dat.size()); \
  for(int i= 0; i < d; i+= a) loop body; \
  k= a; \
 }
 /* f -> g s.t. g(n) = sum_{m | n} f(m) */
 void divisor_zeta() { ARRAY_ON_DIVISORS_STEP(ARRAY_ON_DIVISORS_UP, dat[i + j].second+= dat[i + j - k].second) }
 /* f -> h s.t. f(n) = sum_{m | n} h(m) */
 void divisor_mobius() { ARRAY_ON_DIVISORS_STEP(ARRAY_ON_DIVISORS_DWN, dat[i + j].second-= dat[i + j - k].second) }
 /* f -> g s.t. g(n) = sum_{n | m} f(m) */
 void multiple_zeta() { ARRAY_ON_DIVISORS_STEP(ARRAY_ON_DIVISORS_DWN, dat[i + j - k].second+= dat[i + j].second) }
 /* f -> h s.t. f(n) = sum_{n | m} h(m) */
 void multiple_mobius() { ARRAY_ON_DIVISORS_STEP(ARRAY_ON_DIVISORS_UP, dat[i + j - k].second-= dat[i + j].second) }
 /* f -> g s.t. g(n) = sum_{m | n} f(m), add(T& a, T b): a += b */
 template <class F> void divisor_zeta(const F& add) { ARRAY_ON_DIVISORS_STEP(ARRAY_ON_DIVISORS_UP, add(dat[i + j].second, dat[i + j - k].second)) }
 /* f -> h s.t. f(n) = sum_{m | n} h(m), sub(T& a, T b): a -= b */
 template <class F> void divisor_mobius(const F& sub) { ARRAY_ON_DIVISORS_STEP(ARRAY_ON_DIVISORS_DWN, sub(dat[i + j].second, dat[i + j - k].second)) }
 /* f -> g s.t. g(n) = sum_{n | m} f(m), add(T& a, T b): a += b */
 template <class F> void multiple_zeta(const F& add) { ARRAY_ON_DIVISORS_STEP(ARRAY_ON_DIVISORS_DWN, add(dat[i + j - k].second, dat[i + j].second)) }
 /* f -> h s.t. f(n) = sum_{n | m} h(m), sub(T& a, T b): a -= b */
 template <class F> void multiple_mobius(const F& sub) { ARRAY_ON_DIVISORS_STEP(ARRAY_ON_DIVISORS_UP, sub(dat[i + j - k].second, dat[i + j].second)) }
#undef ARRAY_ON_DIVISORS_UP
#undef ARRAY_ON_DIVISORS_DWN
#undef ARRAY_ON_DIVISORS_STEP
 // f(p, e): p^e での乗法的関数の値。全約数に配る。
 template <class F> void set_multiplicative(const F& f) {
  int k= 1;
  dat[0].second= 1;
  for(auto [p, e]: factors)
   for(int m= k, d= 1; d <= e; ++d)
    for(int i= 0; i < m;) dat[k++].second= dat[i++].second * f(p, d);
 }
 void set_totient() {
  int k= 1;
  dat[0].second= 1;
  for(auto [p, e]: factors) {
   Int b= Int(p - 1);
   for(int m= k; e--; b*= p)
    for(int i= 0; i < m;) dat[k++].second= dat[i++].second * b;
  }
 }
 void set_mobius() { set_multiplicative([](auto, auto e) { return e == 1 ? -1 : 0; }); }
};
