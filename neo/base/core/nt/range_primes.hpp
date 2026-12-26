#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <vector>
#include "neo/base/core/nt/enumerate_primes.hpp"
#include "neo/base/core/nt/is_prime.hpp"
#include "neo/base/core/nt/isqrt.hpp"
// lo ≤ p ≤ hi の素数を小さい順に返す (0 ≤ lo ≤ hi < 2^64)。
//
// enumerate_primes と同じ、1 バイトに 30 個の数を持つ車輪のビットの篩を、区間のところだけ回す。512 KB の区画ごとに独立に、
// 163 以下の素数は周期の型で、4000 以下は 210 の車輪の 7 周ずつ、28000 以下は 30 の車輪の 1 周ずつ、それより大きい素数は
// 倍数を 1 つずつ消す。区画の手前から始まる周は、手前に取った余白へはみ出して書く。
//
// 篩う素数は √hi 以下で足りるが、区間の幅 w に比べて √hi が大きいときは 4w までで止め、残った数を is_prime で確かめる。
// 狭い区間なら、hi が 10^18 でも √hi 以下の素数を作らずに済む。篩う素数の列は、次の呼び出しのために残しておく。
//
// k 番目の素数を返す kth_primes は、30 の車輪の篩をそのまま使うので enumerate_primes.hpp にある。
namespace range_primes_internal {
using enumerate_primes_internal::BI, enumerate_primes_internal::BITVAL, enumerate_primes_internal::WBIT, enumerate_primes_internal::WOFF, enumerate_primes_internal::WR;
using enumerate_primes_internal::cross_all, enumerate_primes_internal::Presieve, enumerate_primes_internal::presieve, enumerate_primes_internal::SievingPrime;
using enumerate_primes_internal::u32, enumerate_primes_internal::u64, enumerate_primes_internal::u8;
// PSPLIT 以下は 210 の車輪、MARGIN 以下は 30 の車輪で消す。MARGIN は区画の前後の余白のバイト数でもある。
inline constexpr u32 PSPLIT= 4000, MARGIN= 7 * PSPLIT, SEG= 1 << 15, BLOCK= 1 << 19;
// r 以上で 30 と互いに素な最小の数の番号 (r < 30)
inline constexpr std::array<u8, 30> NEXT= [] {
 std::array<u8, 30> t{};
 for(u32 r= 0; r < 30; ++r)
  while(WR[t[r]] < r) ++t[r];
 return t;
}();
// 周の中の i 番目の位置から次の位置までのバイトの差は a GAP[i] + CARRY[c][i] (p = 30 a + WR[c])
inline constexpr u8 GAP[8]= {6, 4, 2, 4, 2, 4, 6, 2};
inline constexpr std::array<std::array<u8, 8>, 8> CARRY= [] {
 std::array<std::array<u8, 8>, 8> t{};
 for(u32 c= 0; c < 8; ++c)
  for(u32 i= 0; i < 8; ++i) t[c][i]= (u8)((i < 7 ? WOFF[c][i + 1] : WR[c]) - WOFF[c][i]);
 return t;
}();
class Sieve {
 std::vector<SievingPrime> st_;  // MARGIN 以下の素数。PSPLIT 以下、それより大きいものの順で、それぞれ類ごとに並べる
 u32 beg_[2][9]= {};
 const u32 *large_, *end_;  // MARGIN より大きい素数
 std::vector<u64> buf_;
public:
 // [p, end) は昇順の素数の列で、使う間は残しておく。
 Sieve(const u32* p, const u32* end, u64 nbytes): end_(end), buf_((2 * MARGIN + std::min<u64>(nbytes, BLOCK)) / 8 + 8) {
  p= std::upper_bound(p, end, Presieve::PMAX), large_= std::upper_bound(p, end, MARGIN);
  st_.resize((std::size_t)(large_ - p));
  u32 n[2][8]= {}, sum= 0;
  for(const u32* q= p; q != large_; ++q) ++n[*q > PSPLIT][BI[*q % 30]];
  for(u32 h= 0; h < 2; ++h) {
   for(u32 c= 0; c < 8; ++c) beg_[h][c]= sum, sum+= n[h][c], n[h][c]= beg_[h][c];
   beg_[h][8]= sum;
  }
  for(; p != large_; ++p) st_[n[*p > PSPLIT][BI[*p % 30]]++].a= *p / 30;
 }
 // 30 b0 からの nbytes バイト (nbytes ≤ BLOCK) を篩い、語の列の先頭を返す。篩う素数はどれも 30 b0 + 29 より小さいこと。
 u64* run(u64 b0, u32 nbytes) {
  u8* const blk= reinterpret_cast<u8*>(buf_.data()) + MARGIN;
  presieve().fill(blk, nbytes, b0);
  // b0 を含む周 (210 の車輪なら 7 周のまとまり) から始める
  for(u32 h= 0; h < 2; ++h)
   for(u32 c= 0; c < 8; ++c)
    for(u32 k= beg_[h][c]; k < beg_[h][c + 1]; ++k) {
     const u32 a= st_[k].a, p= 30 * a + WR[c];
     st_[k].pos= MARGIN - (u32)((b0 - a) % (h ? p : 7 * p));
    }
  u8* seg= blk - MARGIN;
  for(u32 done= 0, len= MARGIN; done < nbytes; len= 0) {
   const u32 n= std::min(SEG, nbytes - done);
   len+= n, done+= n;
   cross_all<true>(seg, len, st_.data(), beg_[0]), cross_all<false>(seg, len, st_.data(), beg_[1]);
   seg+= len;
  }
  for(const u32* l= large_; l != end_; ++l) {
   const u32 p= *l, a= p / 30, c= BI[p % 30];
   const u64 m= (30 * b0 - 1) / p + 1;  // 区画の最初の倍数は p m 以上
   u32 i= NEXT[m % 30];
   for(u64 q= m / 30 * p + (u64)a * WR[i] + WOFF[c][i] - b0; q < nbytes; i= (i + 1) & 7) blk[q]&= (u8) ~(1u << WBIT[c][i]), q+= (u64)a * GAP[i] + CARRY[c][i];
  }
  std::memset(blk + nbytes, 0, 8);
  return reinterpret_cast<u64*>(blk);
 }
};
// hi 以下を含む素数の列。前に作った列で足りれば使い回す。
inline const std::vector<u32>& primes_upto(u32 hi) {
 static std::vector<u32> ps;
 static u32 done= 0;
 if(done < hi) ps= enumerate_primes(done= hi);
 return ps;
}
inline std::vector<u64> between(u64 lo, u64 hi) {
 std::vector<u64> res;
 if(lo > hi) return res;
 const u64 w= hi - lo, sq= isqrt_internal::isqrt(hi), lim= std::max<u64>(Presieve::PMAX, w < sq / 32 ? 4 * w : sq);
 const std::vector<u32>& ps= primes_upto((u32)lim);
 const u32* const end= std::upper_bound(ps.data(), ps.data() + ps.size(), (u32)lim);
 res.reserve((std::size_t)((double)w / std::max(1.0, std::log((double)hi) - 1.1)) + 8);
 // lim 以下は列から取り、それより大きい所だけを篩う (そこでは、篩う素数の倍数はどれも合成数)
 for(const u32* p= std::lower_bound(ps.data(), end, lo); p != end && *p <= hi; ++p) res.push_back(*p);
 if(hi <= lim) return res;
 lo= std::max(lo, lim + 1);
 const u64 first= lo / 30, last= hi / 30;
 Sieve sieve(ps.data(), end, last - first + 1);
 for(u64 b0= first; b0 <= last; b0+= BLOCK) {
  const u32 nbytes= (u32)std::min<u64>(BLOCK, last - b0 + 1), nw= (nbytes + 7) / 8;
  u64* const s= sieve.run(b0, nbytes);
  u8* const blk= reinterpret_cast<u8*>(s);
  for(u32 i= 0; i < 8; ++i) {
   if(b0 == first && WR[i] < lo - 30 * first) blk[0]&= (u8) ~(1u << i);
   if(b0 + nbytes - 1 == last && WR[i] > hi - 30 * last) blk[nbytes - 1]&= (u8) ~(1u << i);
  }
  if(lim < sq) {
   for(u32 k= 0; k < nw; ++k)
    for(u64 x= s[k]; x; x&= x - 1)
     if(const u64 p= 30 * b0 + 240 * k + BITVAL[std::countr_zero(x)]; is_prime(p)) res.push_back(p);
   continue;
  }
  std::size_t c= 0;
  for(u32 k= 0; k < nw; ++k) c+= (std::size_t)std::popcount(s[k]);
  const std::size_t z= res.size();
  res.resize(z + c);
  u64* out= res.data() + z;
  for(u32 k= 0; k < nw; ++k)
   for(u64 x= s[k]; x; x&= x - 1) *out++= 30 * b0 + 240 * k + BITVAL[std::countr_zero(x)];
 }
 return res;
}
}
inline std::vector<unsigned long long> enumerate_primes_between(unsigned long long lo, unsigned long long hi) { return range_primes_internal::between(lo, hi); }
