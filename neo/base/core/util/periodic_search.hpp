#pragma once
#include <cassert>
#include <limits>
#include <type_traits>
#include <utility>
// 周期 n の数列 f (f(i + n) = f(i)) の極小点と極大点を Fibonacci 探索で求める。
// 記事 AtCoder Algorithm Lectures「極値探索アルゴリズム」の 6.1 節の核 (l, m, r) を、
// 9.2 節の周期版の初期値で使う。f(i-1) >= f(i) <= f(i+1) (添字は n を法とし、等号を含む) を
// 満たす i を極小点といい、極大点は不等号を逆にしたもの。単峰な周期数列なら最小点 (最大点) を返す。
// f (または less) を呼ぶ回数は、F_k >= n となる最小の k 以下。n = 1 は 0 を返す。
// n は max_period = 2880067194370816120 (F_90) 以下に限る (2n、n + F_{k+1}、l + r - m が long long に収まる上限)。
namespace periodic_search_internal {
// 周期 n の上限。2n、n + F_{k+1}、l + r - m が long long に収まる最大の n。
// n = F_90 = 2880067194370816120 のとき n + F_{91} = F_92 = 7540113804746346429 で long long に収まり、
// n = F_90 + 1 では n + F_92 が F_93 = 12200160415121876738 を超える。
inline constexpr long long max_period= 2880067194370816120LL;
// 記事 6.1 の Fibonacci_Search_For_Fibonacci_Length(l, m, r, f)。
// g(l) >= g(m) <= g(r) (MAX では不等号を逆にしたもの) と、
// (m - l, r - m) が隣り合う Fibonacci 数であることを前提にする。
// f は [0, 2n] の外でも呼ばれ、その外では +∞ (MAX では −∞) を返すこと。
// 返すのは (m, g(m))。
template <bool MAX, class F> [[gnu::always_inline]] inline auto fib_search(long long l, long long m, long long r, const F& f) {
 using T= std::decay_t<decltype(f(m))>;
 T fm= f(m);
 while(r - l > 2) {
  // r >= m なので r - m は負にならず、l + (r - m) は r 以下。l + r を先に足すと、
  // l と r がともに n の近くにあるとき long long からあふれる。
  long long x= l + (r - m);
  T val= f(x);
  bool better;
  if constexpr(MAX) better= val > fm;
  else better= val < fm;
  if(better) std::swap(m, x), fm= std::move(val);
  if(x < m) l= x;
  else r= x;
 }
 return std::pair<long long, T>{m, std::move(fm)};
}
// F_k >= n となる最小の k と、その次の F_{k+1} を (F_k, F_{k+1}) で返す。
[[gnu::always_inline]] inline std::pair<long long, long long> fibonacci_length(long long n) {
 long long a= 1, b= 1;  // (F_1, F_2)
 while(a < n) {
  long long t= a + b;
  a= b, b= t;
 }
 return {a, b};
}
// 値を作らずに less(i, j) = f(i) < f(j) だけで比べるための、g(i) の代わりの値。
// out は周期の外 (0 <= i <= 2n でない) を表し、+∞ か −∞ として振る舞う。
template <class Less> struct less_value {
 const Less* less;
 long long i;
 bool out;
};
template <class Less> [[gnu::always_inline]] inline bool operator<(const less_value<Less>& x, const less_value<Less>& y) {
 if(x.out) return false;
 if(y.out) return true;
 return (*x.less)(x.i, y.i);
}
template <class Less> [[gnu::always_inline]] inline bool operator>(const less_value<Less>& x, const less_value<Less>& y) {
 if(x.out) return false;
 if(y.out) return true;
 return (*y.less)(y.i, x.i);
}
// g(i) = f(i mod n) (0 <= i <= 2n)、それ以外は +∞ (MAX では −∞)。
// g は周期 n なので、i と i + n がともに評価されることがある。同じ添字を f に 2 度渡さないよう、
// 一度取った値を覚えて使い回す (記事 3 章)。評価点の数は F_k >= n の k 以下なので、表は 100 個で足りる。
template <bool MAX, class F> [[gnu::always_inline]] inline auto periodic_search(const F& f, long long n) {
 using T= std::decay_t<decltype(f(0LL))>;
 assert(n >= 1);
 assert(n <= max_period);
 if(n == 1) return std::pair<long long, T>{0, f(0)};
 auto [a, b]= fibonacci_length(n);
 const long long two_n= 2 * n;
 constexpr T pad= std::numeric_limits<T>::has_infinity
                     ? (MAX ? -std::numeric_limits<T>::infinity() : std::numeric_limits<T>::infinity())
                     : (MAX ? std::numeric_limits<T>::lowest() : std::numeric_limits<T>::max());
 T memo_val[100];
 long long memo_idx[100];
 int memo_size= 0;
 auto g= [&](long long i) -> T {
  if(i < 0 || two_n < i) return pad;
  const long long j= i % n;
  for(int t= 0; t < memo_size; ++t)
   if(memo_idx[t] == j) return memo_val[t];
  T v= f(j);
  memo_idx[memo_size]= j, memo_val[memo_size]= v, ++memo_size;
  return v;
 };
 auto [m, fm]= fib_search<MAX>(n - a, n, n + b, g);
 return std::pair<long long, T>{m % n, std::move(fm)};
}
template <bool MAX, class Less> [[gnu::always_inline]] inline long long periodic_search_by(const Less& less, long long n) {
 assert(n >= 1);
 assert(n <= max_period);
 if(n == 1) return 0;
 auto [a, b]= fibonacci_length(n);
 const long long two_n= 2 * n;
 auto g= [&](long long i) {
  const bool out= i < 0 || two_n < i;
  return less_value<Less>{&less, out ? 0 : i % n, out};
 };
 return fib_search<MAX>(n - a, n, n + b, g).first % n;
}
}  // namespace periodic_search_internal
// 周期 n の数列 f の極小点を 1 つ求める。返すのは (添字, f(添字)) で、添字は [0, n)。
// f は [0, n) の添字でだけ呼ぶ。値の組を使い回すので、同じ添字を 2 度呼ぶことはない。
template <class F> [[gnu::always_inline]] inline auto periodic_local_min(const F& f, long long n) {
 return periodic_search_internal::periodic_search<false>(f, n);
}
// 周期 n の数列 f の極大点を 1 つ求める。極大点は −f で求めるのではなく、比較の向きを変えて求める。
template <class F> [[gnu::always_inline]] inline auto periodic_local_max(const F& f, long long n) {
 return periodic_search_internal::periodic_search<true>(f, n);
}
// less(i, j) = f(i) < f(j) を渡し、値を作らずに極小点の添字を返す形。
template <class Less> [[gnu::always_inline]] inline long long periodic_local_min_by(const Less& less, long long n) {
 return periodic_search_internal::periodic_search_by<false>(less, n);
}
// 同じ less を渡し、極大点の添字を返す形。
template <class Less> [[gnu::always_inline]] inline long long periodic_local_max_by(const Less& less, long long n) {
 return periodic_search_internal::periodic_search_by<true>(less, n);
}
