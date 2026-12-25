#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <vector>
#include "neo/base/core/nt/isqrt.hpp"
// n 以下の無平方数の個数。0 ≤ n ≤ 10^18。
//   unsigned long long squarefree_count(unsigned long long n);
//
// Q(n) = Σ_d μ(d) ⌊n / d^2⌋ の d を、2310 = 2·3·5·7·11 と互いに素な数に限る。
// 2, 3, 5, 7, 11 の分は、C(x) = (x 以下で 4, 9, 25, 49, 121 のどれでも割れない数の個数) にまとまる。
//   Q(n) = Σ_{b ⊥ 2310} μ(b) C(⌊n / b^2⌋)
// b ≤ c は直に足す。b > c は w = ⌊n / b^2⌋ ごとにまとめる。
//   Σ_{b > c} μ(b) C(⌊n / b^2⌋) = Σ_{w ≤ V, w は 4, 9, 25, 49, 121 で割れない} (M'(⌊√(n/w)⌋) - M'(c))
// ここで M'(y) は 2310 と互いに素な b ≤ y の μ(b) の和で、V = ⌊n / (c+1)^2⌋。
// M'(y) は、y ≤ c なら累積和を引く。y が m = 13c 以下なら、c より先の μ を w ごとの箱に足してから後ろから累積する。
// それより大きい y (w が小さい方) は、双曲線の式で w の大きい方から順に求める。
//   M'(y) = 1 - Σ_{2 ≤ j ≤ s} M'(y / j) - Σ_{d ≤ s} μ(d) E(y / d) + M'(s) E(s)
// s = ⌊√y⌋、j と d は 2310 と互いに素な数、E(x) は x 以下のそういう数の個数。
// μ は篩の配列を作らず、13 以上の素数の積を順にたどって数える。箱に足すのは μ + 1 なので、μ = -1 の数は何もしなくてよい。
// c は n^{0.4} に比例させる。手間は O(n^{2/5}) ほど、記憶は n = 10^18 で 10 MB ほど。
namespace squarefree_internal {
using u32= unsigned;
using u64= unsigned long long;
using i64= long long;
using u128= unsigned __int128;
using isqrt_internal::isqrt;
inline constexpr u32 W= 2310, PHI= 480;
// rank[r] は [1, r] のうち 2310 と互いに素な数の個数。res は 2310 未満のそういう数を小さい順に並べたもの。
struct Wheel {
 std::array<std::uint16_t, W> rank{};
 std::array<std::uint16_t, PHI> res{};
};
inline constexpr Wheel WHEEL= [] {
 Wheel w;
 u32 k= 0;
 for(u32 r= 1; r < W; ++r) {
  if(r % 2 && r % 3 && r % 5 && r % 7 && r % 11) w.res[k++]= std::uint16_t(r);
  w.rank[r]= std::uint16_t(k);
 }
 return w;
}();
// x 以下の、2310 と互いに素な数の個数。
[[gnu::always_inline]] inline u32 rank(u32 x) { return x / W * PHI + WHEEL.rank[x % W]; }
// x 以下で 4, 9, 25, 49 のどれでも割れない数の表。44100 の周期で 27648 個ずつ増える。
struct Squares {
 static constexpr u32 P= 44100, PER= 27648;
 std::array<std::uint16_t, P> t{};
 Squares() {
  u32 k= 0;
  for(u32 r= 1; r < P; ++r) k+= bool(r % 4 && r % 9 && r % 25 && r % 49), t[r]= std::uint16_t(k);
 }
 [[gnu::always_inline]] u64 count7(u64 x) const { return x / P * PER + t[x % P]; }
 // 121 でも割れない数。
 [[gnu::always_inline]] u64 operator()(u64 x) const { return count7(x) - count7(x / 121); }
};
// 素数 p と、p^2 で割るための掛け算とシフト。
struct Prime {
 u64 mul;
 u32 p, shift;
 [[gnu::always_inline]] u64 by_square(u64 a) const { return u64((u128(a) * mul) >> 64) >> shift; }
};
// 13 以上 limit 以下の素数と、その後ろの番兵。
inline std::vector<Prime> primes(u32 limit) {
 std::vector<Prime> res;
 std::vector<char> comp(limit / 2 + 1, 0);  // comp[i] は 2i + 1 が合成数かどうか
 for(u64 p= 3; p <= limit; p+= 2) {
  if(comp[p / 2]) continue;
  for(u64 q= p * p; q <= limit; q+= 2 * p) comp[q / 2]= 1;
  if(p < 13) continue;
  const u64 sq= p * p;
  const u32 sh= u32(std::bit_width(sq)) - 1;
  res.push_back({u64((u128(1) << (64 + sh)) / sq) + 1, u32(p), sh});
 }
 res.push_back({0, ~0u, 0});
 return res;
}
// 2310 と互いに素な m 以下の数を、素数の小さい順の積としてたどり、μ + 1 を low (x ≤ c) か box (x > c) に足す。
struct Walk {
 u64 n;
 u32 c, m;
 const Prime* pr;
 int *low, *box;  // low[rank(x)]、box[⌊n / x^2⌋]
 void add(u32 x, int v) {
  if(x <= c) low[rank(x)]+= v;
  else box[n / (u64(x) * x)]+= v;
 }
 // x の素因数は、どれも pr[i] より小さい。mu = μ(x)。
 void dfs(int i, u32 x, int mu) {
  const u32 top= m / x;
  for(; u64(pr[i].p) * pr[i].p <= top; ++i) {
   const u32 p= pr[i].p, y= x * p;
   if(mu != 1) add(y, 1 - mu);
   dfs(i + 1, y, -mu);
   for(u64 z= u64(y) * p; z <= m; z*= p) add(u32(z), 1), dfs(i + 1, u32(z), 0);
  }
  // 残りの素数は、x p より先に伸びない。
  if(mu == 1) return;
  const int v= 1 - mu;
  for(const u32 half= c / x; pr[i].p <= half; ++i) low[rank(x * pr[i].p)]+= v;
  if(pr[i].p > top) return;
  const u64 a= n / (u64(x) * x);
  for(; pr[i].p <= top; ++i) box[pr[i].by_square(a)]+= v;
 }
};
// 小さい n は、μ を √n まで篩って足す。
inline u64 small_count(u64 n) {
 const u32 r= u32(isqrt(n));
 std::vector<signed char> mu(r + 1, 1);
 std::vector<char> comp(r + 1, 0);
 for(u32 p= 2; p <= r; ++p) {
  if(comp[p]) continue;
  for(u32 q= p; q <= r; q+= p) comp[q]= 1, mu[q]= -mu[q];
  for(u64 q= u64(p) * p; q <= r; q+= u64(p) * p) mu[q]= 0;
 }
 u64 res= 0;
 for(u32 d= 1; d <= r; ++d) res+= u64(i64(mu[d]) * i64(n / (u64(d) * d)));
 return res;
}
inline constexpr u64 SMALL= 10000000;
// 直に足す b の上限。n ≥ SMALL で使う。
inline u32 cut(u64 n) { return std::max(u32(isqrt(isqrt(n))), u32(std::pow(double(n), 0.4) * 0.09) + 1); }
// pr は cut(n) 以下の 13 以上の素数をすべて含むこと。
inline u64 count(u64 n, const Prime* pr, const Squares& C) {
 const u32 c= cut(n), m= u32(std::min<u64>(u64(13) * c, isqrt(n)));
 const u32 V= u32(n / (u64(c + 1) * (c + 1))), K= u32(n / (u64(m + 1) * (m + 1)));
 const u32 rc= rank(c);
 std::vector<int> low(rc + 1, 0), box(V + 1, 0);
 Walk walk{n, c, m, pr, low.data(), box.data()};
 low[1]= 2;
 walk.dfs(0, 1, 1);
 // low を M' の累積に直しながら、b ≤ c の分を足す。1 < d ≤ n^{1/4} の d は、双曲線の式で使うので μ と一緒に控える。
 struct Term {
  u64 inv;  // x / d を掛け算で出す
  u32 d;
  int mu;
 };
 const u32 quarter= u32(isqrt(isqrt(n)));
 std::vector<Term> terms;
 terms.reserve(rank(quarter));
 i64 res= 0;
 for(u32 j= 0; j < rc; ++j) {
  const u32 b= j / PHI * W + WHEEL.res[j % PHI];
  const int mu= low[j + 1] - 1;
  low[j + 1]= low[j] + mu;
  if(b > 1 && b <= quarter) terms.push_back({~u64(0) / b + 1, b, mu});
  if(mu) res+= mu * i64(C(n / (u64(b) * b)));
 }
 std::vector<char> good(V + 1, 1);
 for(u32 s: {4u, 9u, 25u, 49u, 121u})
  for(u32 w= s; w <= V; w+= s) good[w]= 0;
 // w > K の M'(⌊√(n/w)⌋) は、箱を後ろから累積すれば出る (box[w] に上書きする)。
 int sum= low[rc] + int(rc);
 for(u32 w= V; w > K; --w) {
  sum+= box[w];
  if(good[w]) box[w]= sum - int(rank(u32(isqrt(n / w))));
 }
 // w ≤ K は双曲線の式。
 for(u32 w= K; w >= 1; --w) {
  if(!good[w]) continue;
  const u32 x= u32(isqrt(n / w)), s= u32(isqrt(x)), t= rank(s);
  i64 acc= 1 - i64(rank(x)) + i64(t) * low[t];
  for(u32 h= 0; h + 1 < t; ++h) {
   const auto [inv, d, mu]= terms[h];
   const u32 q= u32((u128(x) * inv) >> 64), rq= rank(q);
   acc-= i64(mu) * rq + (q > c ? box[w * u64(d) * d] : low[rq]);
  }
  box[w]= int(acc);
 }
 for(u32 w= 1; w <= V; ++w)
  if(good[w]) res+= box[w] - low[rc];
 return u64(res);
}
}
// n 以下の無平方数の個数。0 ≤ n ≤ 10^18。
inline unsigned long long squarefree_count(unsigned long long n) {
 namespace in= squarefree_internal;
 assert(n <= 1000000000000000000ull);
 if(n < in::SMALL) return in::small_count(n);
 const in::Squares squares;
 return in::count(n, in::primes(in::cut(n)).data(), squares);
}
// 問いの列をまとめて受ける版。素数の表を 1 回だけ作る。
// 返す値は squarefree_count(n) と同じで、順番は ns の順。0 ≤ n ≤ 10^18。
inline std::vector<unsigned long long> squarefree_count(const std::vector<unsigned long long>& ns) {
 namespace in= squarefree_internal;
 std::vector<unsigned long long> res(ns.size(), 0);
 unsigned long long N= 0;
 for(auto n: ns) assert(n <= 1000000000000000000ull), N= std::max(N, n);
 std::vector<in::Prime> pr;
 if(N >= in::SMALL) pr= in::primes(in::cut(N));
 const in::Squares squares;
 for(std::size_t i= 0; i < ns.size(); ++i) res[i]= ns[i] < in::SMALL ? in::small_count(ns[i]) : in::count(ns[i], pr.data(), squares);
 return res;
}
