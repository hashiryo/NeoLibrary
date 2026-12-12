#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <vector>
// n 以下の無平方数の個数。Q(n) = Σ_{d=1}^{⌊√n⌋} μ(d) ⌊n / d^2⌋。0 ≤ n ≤ 10^18。
//   unsigned long long squarefree_count(unsigned long long n);
//
// √n は 10^18 で 10^9 になり、μ をそこまで篩えない。D = min(√n, 2×10^7) で切り、d ≤ n^{1/3} の分は
// μ(d) を 1 つずつ直に足し、n^{1/3} < d ≤ D の分は ⌊n/d^2⌋ が同じになる d の区間 (d, ⌊√(n/v)⌋] をまとめて
// M の差で足す (区間の数は O(n^{1/3}))。d ≤ n^{1/3} では ⌊n/d^2⌋ が d ごとに変わるので、区間にまとめずに
// 1 つずつ足したほうが速い。
// d > D の分は v = ⌊n/d^2⌋ ごとにまとめると、部分和分で
//   Σ_{d>D} μ(d) ⌊n/d^2⌋ = Σ_{v=1}^{V} (M(⌊√(n/v)⌋) - M(D))   (V = ⌊n/(D+1)^2⌋)
// になる。M(y) は y ≤ D が篩の累積和、y > D は双曲線の方法で
//   M(y) = 1 - Σ_{i=2}^{u} M(⌊y/i⌋) - Σ_{e≤t1} μ(e) ⌊y/e⌋ + u M(t1)   (u = ⌊√y⌋、t1 = ⌊y/(u+1)⌋)
// をメモしながら求める。y > D で必要になる値は ⌊√(n/v)⌋ とその床の商だけで、数は少ない
// (D = 2×10^7、n = 10^18 で 5000 個ほど) ので、開番地法の小さな表に入れる。
// μ の篩は線形篩 (Euler の篩)。⌊y/i⌋ は 1/i の double との積で求め、割り算を避ける (y < 2^51 なら正確)。
// 手間は O(D) と O(n D^{-3/2}) と O(n^{1/3})。
namespace squarefree_internal {
using u8= unsigned char;
using u32= unsigned;
using u64= unsigned long long;
using i64= long long;
using u128= unsigned __int128;
inline u64 isqrt(u64 n) {
 u64 r= (u64)std::sqrt((double)n);
 while((u128)r * r > n) --r;
 while((u128)(r + 1) * (r + 1) <= n) ++r;
 return r;
}
inline u64 icbrt(u64 n) {
 u64 r= (u64)std::cbrt((double)n);
 while((u128)r * r * r > n) --r;
 while((u128)(r + 1) * (r + 1) * (r + 1) <= n) ++r;
 return r;
}
// μ の篩と、その累積和 M、y > D の M のメモ。
struct Mertens {
 u64 D= 0;
 std::vector<signed char> mu;  // μ(e)、e ≤ D
 std::vector<int> M;           // M[y] = Σ_{e≤y} μ(e)
 std::vector<double> rt;       // 1/i (i ≤ √D の範囲+α)
 std::vector<u64> key;         // y > D のメモ (開番地法。key 0 は空)
 std::vector<i64> val;
 std::size_t used= 0;  // メモに入っている数
 // ⌊y/i⌋。y < 2^51 なら、(y + 0.5) * (1.0 / i) の丸め誤差は (y/i) 2^-51 より小さく、
 // y/i の小数部分 (0 か 1/i 以上) を越えないので、floor で正確に ⌊y/i⌋ が出る。
 [[gnu::always_inline]] u64 fdiv(u64 y, u64 i) const { return (u64)(((double)y + 0.5) * rt[i]); }
 // D は篩の上限、ymax は query に渡しうる最大の y。
 void build(u64 D_, u64 ymax) {
  D= D_;
  mu.assign(D + 1, 0), M.assign(D + 1, 0);
  mu[1]= 1;
  {
   std::vector<u32> primes;
   std::vector<u8> comp((D >> 3) + 1, 0);
   for(u64 i= 2; i <= D; ++i) {
    if(!((comp[i >> 3] >> (i & 7)) & 1)) primes.push_back((u32)i), mu[i]= -1;
    for(u32 p: primes) {
     const u64 m= (u64)p * i;
     if(m > D) break;
     comp[m >> 3]|= (u8)(1u << (m & 7));
     if(i % (u64)p == 0) {
      mu[m]= 0;
      break;
     }
     mu[m]= (signed char)-mu[i];
    }
   }
  }
  int s= 0;
  for(u64 i= 1; i <= D; ++i) s+= mu[i], M[i]= s;
  rt.assign(isqrt(ymax) + 2, 0);
  for(std::size_t i= 1; i < rt.size(); ++i) rt[i]= 1.0 / (double)i;
  key.assign(1 << 16, 0), val.assign(1 << 16, 0), used= 0;
 }
 // メモの表の位置。表の大きさに合わせて、積の上の lg ビットを取る。
 [[gnu::always_inline]] static std::size_t slot(u64 y, int sh, std::size_t mask) {
  return (std::size_t)((y * 0x9E3779B97F4A7C15ull) >> sh) & mask;
 }
 // メモの表を 2 倍にする。問いをまたいで同じ表を使うと入る数が増えるので、あふれる前に広げる。
 void grow() {
  const std::size_t nsz= key.size() * 2;
  const int sh= 64 - __builtin_ctzll((unsigned long long)nsz);
  const std::size_t nmask= nsz - 1;
  std::vector<u64> nkey(nsz, 0);
  std::vector<i64> nval(nsz, 0);
  for(std::size_t i= 0; i < key.size(); ++i) {
   if(!key[i]) continue;
   std::size_t h= slot(key[i], sh, nmask);
   while(nkey[h]) h= (h + 1) & nmask;
   nkey[h]= key[i], nval[h]= val[i];
  }
  key.swap(nkey), val.swap(nval);
 }
 i64 query(u64 y) {
  if(y <= D) return M[y];
  std::size_t mask= key.size() - 1;
  int sh= 64 - __builtin_ctzll((unsigned long long)key.size());
  std::size_t h= slot(y, sh, mask);
  while(key[h] && key[h] != y) h= (h + 1) & mask;
  if(key[h]) return val[h];
  const u64 u= isqrt(y), t1= y / (u + 1);
  i64 s= 1;
  for(u64 i= 2; i <= u; ++i) s-= query(fdiv(y, i));
  for(u64 e= 1; e <= t1; ++e) s-= (i64)mu[e] * (i64)fdiv(y, e);
  s+= (i64)u * M[t1];
  // 表が半分を超えたら広げてから入れる (空きが無いと探す輪が終わらない)。
  if((used + 1) * 2 >= key.size()) {
   grow(), mask= key.size() - 1, sh= 64 - __builtin_ctzll((unsigned long long)key.size());
   h= slot(y, sh, mask);
   while(key[h]) h= (h + 1) & mask;
  }
  ++used;
  return key[h]= y, val[h]= s;
 }
};
// D まで篩った表 mt を使い、n 以下の無平方数の個数を求める。n ≤ 10^18、D = min(√(max n), 2×10^7)。
inline unsigned long long count_with(Mertens& mt, u64 D, u64 n) {
 const u64 R= isqrt(n), dn= D < R ? D : R, D0= dn < icbrt(n) ? dn : icbrt(n);
 i64 total= 0;
 // d ≤ D0: μ(d) を 1 つずつ直に足す
 for(u64 d= 1; d <= D0; ++d) total+= (i64)mt.mu[d] * (i64)(n / (d * d));
 // D0 < d ≤ dn: ⌊n/d^2⌋ が同じ d の区間をまとめて足す
 for(u64 d= D0 + 1; d <= dn;) {
  const u64 v= n / (d * d), d2= std::min(dn, isqrt(n / v));
  total+= (i64)v * (mt.M[d2] - mt.M[d - 1]);
  d= d2 + 1;
 }
 // d > dn: v = ⌊n/d^2⌋ ごとに
 if(R > dn) {
  const u64 V= n / ((dn + 1) * (dn + 1));
  i64 s= 0;
  for(u64 v= 1; v <= V; ++v) s+= mt.query(isqrt(n / v));
  total+= s - (i64)V * mt.M[dn];
 }
 return (u64)total;
}
}
// n 以下の無平方数の個数。0 ≤ n ≤ 10^18。Θ(n^{2/5}) 時間ほど、O(n^{2/5}) の場所。
inline unsigned long long squarefree_count(unsigned long long n) {
 using namespace squarefree_internal;
 assert(n <= 1000000000000000000ull);
 if(n == 0) return 0;
 const u64 R= isqrt(n), D= std::min<u64>(R, 20000000);
 squarefree_internal::Mertens mt;
 mt.build(D, R);
 return count_with(mt, D, n);
}
// 問いの列をまとめて受ける版。μ の篩と M の表を 1 回だけ作り、問いごとに使い回す。
// 返す値は squarefree_count(n) と同じで、順番は ns の順。0 ≤ n ≤ 10^18。
inline std::vector<unsigned long long> squarefree_count(const std::vector<unsigned long long>& ns) {
 using namespace squarefree_internal;
 std::vector<unsigned long long> res(ns.size(), 0);
 u64 N= 0;
 for(auto n: ns) assert(n <= 1000000000000000000ull), N= std::max(N, n);
 if(N == 0) return res;
 const u64 R= isqrt(N), D= std::min<u64>(R, 20000000);
 squarefree_internal::Mertens mt;
 mt.build(D, R);
 for(std::size_t i= 0; i < ns.size(); ++i)
  if(ns[i]) res[i]= count_with(mt, D, ns[i]);
 return res;
}
