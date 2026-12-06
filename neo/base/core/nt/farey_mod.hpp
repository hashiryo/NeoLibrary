#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>
#include "neo/base/core/nt/inv_gcd.hpp"
// 素数 p (< 2^30) を固定して、前計算のあと逆元と冪を O(1) で返す (maspy の 1 問 O(1) の方法)。
//
// 逆元: x ≡ num / den (mod p) で |num| <= L、den < 2^16 となる分数を、x / p を NB 個に区切った区画ごとの
// Farey の表 (Stern-Brocot の中間数で埋める) で引き、x^{-1} = den · num^{-1} とする。|num| <= L の逆元は
// 先に線形の漸化式で作っておく。前計算は O(L + NB)、1 問は区画を 1 回引くだけ。
//
// 冪: 原始根 g を固定して log の表を作り、a^e = g^{e log a} とする。log の表は L までの整数について、
// 最初の K1 個の素数を Pohlig-Hellman で、sqrt(p) までの残りの素数を Farey の表を使った歩みで求め、
// sqrt(p) までの合成数を最小の素因数から、sqrt(p) より大きい i を p = (p / i) i + (p mod i) の関係で埋める。
// g^x は 2^15 ずつの 2 段の表で引く。前計算は O(p^{2/3} log p)、1 問は表を 2 回引くだけ。
// 原始根は構築子に渡すこともできる (渡さないときは p - 1 の試し割りで求める)。
// p が小さい (2 · 10^6 未満) ときは、g の冪をたどって全部の log と逆元を表にする。
//
// どちらも p が素数であることは確かめない。法は 2 <= p < 2^30。p = 2 も受ける。
namespace farey_mod_internal {
using u32= unsigned;
using i32= int;
using u64= unsigned long long;
using u128= unsigned __int128;

constexpr u32 DIRECT= 2000000;  // これ未満の法は全部の表にする
constexpr u32 NB= 1000000;  // Farey の区画の数
constexpr u32 K1= 10;  // 最初に Pohlig-Hellman で解く素数の本数
constexpr u32 SM= 200;  // smooth な数を広げる素数の上限
constexpr u32 WK= 0x2545F491u;  // 2 段目の歩みの指数
constexpr u32 POW_BITS= 15;  // g^x の表の 1 段の幅
constexpr u32 POW_MASK= (1u << POW_BITS) - 1;

// log と逆元の表の上限。Farey の区画 NB に対して p / (2 sqrt(NB)) の 2 倍ほど。埋めたあとに空きの
// 区画が無いかを確かめ、空きがあれば 1.5 倍して埋め直す。
inline u32 log_limit(u32 p) { return std::max<u32>(32768, p / 1000 + 1); }

// R = 2^32 の Montgomery。値は [0, 2p) のまま持つ (p < 2^30)。
struct Mont {
 u32 p= 0, pinv= 0, r1= 0, r2= 0;
 Mont()= default;
 explicit Mont(u32 p_): p(p_) {
  u32 x= (3 * p) ^ 2;  // 下位 5 ビットが正しい
  for(int i= 0; i < 3; ++i) x*= 2 - p * x;
  pinv= x, r1= (0u - p) % p, r2= u32(u64(r1) * r1 % p);
 }
 u32 mul(u32 a, u32 b) const {
  const u64 t= u64(a) * b;
  return u32(t >> 32) + p - u32(u64(u32(t) * pinv) * p >> 32);
 }
 u32 to(u32 a) const { return mul(a, r2); }
 u32 norm(u32 a) const { return a >= p ? a - p : a; }
 u32 from(u32 a) const { return norm(mul(a, 1)); }
 u32 pow(u32 b, u64 e) const {  // b は Montgomery 形
  u32 r= r1;
  for(; e; e>>= 1, b= mul(b, b))
   if(e & 1) r= mul(r, b);
  return r;
 }
 u32 powi(u32 b, u64 e) const { return from(pow(to(b), e)); }  // 普通の形
};

// x / p を NB 個に区切った区画ごとの Farey の分数 (分子 << 16 | 分母)。区画の番号は
// floor(2^64 · NB / p) を掛けた上位 64 bit で引く (x < p では floor(x NB / p) と一致する)。
struct FareyTable {
 u32 p= 0, lim= 0;
 u64 bk= 0;  // floor(2^64 NB / p)
 std::vector<u32> frac;
 void build(u32 p_);
 u32 at(u32 x) const { return frac[u32((u128(x) * bk) >> 64)]; }
};

inline void FareyTable::build(u32 p_) {
 p= p_, lim= log_limit(p_), bk= u64(((u128)NB << 64) / p), frac.assign(NB, 0);
 for(;;) {
  std::fill(frac.begin(), frac.end(), 0);
  bool fail= false;
  auto rec= [&](auto& self, u32 f1, u32 f2, u32 x, u32 y) -> void {
   const u32 a= (f1 >> 16) + (f2 >> 16), b= (f1 & 0xffff) + (f2 & 0xffff);
   if(a >= 0x10000 || b >= 0x10000) {
    fail= true;
    return;
   }
   const u32 f3= (a << 16) | b;
   u32 l= u32((((u64)p * a - lim) * NB - 1) / ((u64)p * b) + 1);
   u32 r= u32((((u64)p * a + lim) * NB) / ((u64)p * b));
   l= std::max(l, x), r= std::min(r, y);
   if(x < l) self(self, f1, f3, x, l);
   for(u32 i= l; i < r; ++i) frac[i]= f3;
   if(r < y) self(self, f3, f2, r, y);
  };
  // [0, fx) は 0/1、[fy, NB/2) は 1/2 で足り、後ろ半分は x → p - x で写す。
  const u32 fx= u32(std::min<u64>((u64)lim * NB / p, NB / 2)), fy= u32(((u64)(p - lim) * NB - 1) / (p * 2ull) + 1);
  for(u32 i= 0; i < fx; ++i) frac[i]= 1;
  if(fx < fy) rec(rec, 1u, 0x10002u, fx, fy);
  for(u32 i= fy; i < NB / 2; ++i) frac[i]= 0x10002u;
  for(u32 i= NB / 2; i < NB; ++i) frac[i]= (frac[NB - 1 - i] * 0xffff0001u ^ 0xffff0000u) + 0x10000u;
  if(!fail) {
   u32 i= 0;
   while(i < NB && frac[i]) ++i;
   if(i == NB) return;
  }
  assert(lim < p / 2 && "Farey の表が埋まらない");
  lim= std::min<u32>(p / 2 + 1, lim + (lim >> 1) + 1);
 }
}

// 原始根。p は 3 以上の素数。
inline u32 primitive_root(u32 p) {
 u32 m= p - 1;
 std::vector<u32> qs;
 for(u32 q= 2; u64(q) * q <= m; ++q)
  if(m % q == 0) {
   qs.push_back(q);
   do m/= q;
   while(m % q == 0);
  }
 if(m > 1) qs.push_back(m);
 auto pow_mod= [p](u64 b, u64 e) {
  u64 r= 1;
  for(; e; e>>= 1, b= b * b % p)
   if(e & 1) r= r * b % p;
  return u32(r);
 };
 for(u32 g= 2; g < p; ++g) {
  bool ok= true;
  for(u32 q: qs)
   if(pow_mod(g, (p - 1) / q) == 1) {
    ok= false;
    break;
   }
  if(ok) return g;
 }
 return 1;
}

// 位数 n の元 z の離散対数を引く baby-step giant-step。表は z^j (j < B) を (鍵 << 32 | j) で
// 4 個ずつの籠に前から詰めて持ち、鍵は Montgomery 形を [0, p) に直した値 (0 にならないので 0 を空きに使う)。
struct Bsgs {
 const Mont& M;
 u32 n, B, bmask, step;  // step = z^{-B} (Montgomery 形)
 std::vector<u64> tab;
 static u32 hash(u32 k) { return (k * 0x9E3779B1u) >> 8; }
 Bsgs(const Mont& M_, u32 z, u32 n_, u32 B_): M(M_), n(n_), B(std::min(B_, n_)) {
  u32 nb= 4;
  while(nb * 6 < B * 5) nb*= 2;  // 籠あたり 1.2 個以下
  bmask= nb - 1, tab.assign(4 * (size_t)nb, 0);
  const u32 z1= M.to(z), z2= M.mul(z1, z1), z3= M.mul(z2, z1), z4= M.mul(z3, z1);
  u32 x[4]= {M.r1, z1, z2, z3};
  for(u32 j= 0; j < B; j+= 4)
   for(u32 d= 0; d < 4; ++d) {
    if(j + d < B) {
     const u32 k= M.norm(x[d]);
     for(u32 b= hash(k) & bmask;; b= (b + 1) & bmask) {
      u64* e= &tab[4 * (size_t)b];
      const int t= (e[0] != 0) + (e[1] != 0) + (e[2] != 0) + (e[3] != 0);  // 前から詰めるので空きの先頭
      if(t < 4) {
       e[t]= (u64)k << 32 | (j + d);
       break;
      }
     }
    }
    x[d]= M.mul(x[d], z4);
   }
  step= M.pow(z1, n - B);
 }
 u32 look(u32 k) const {
  for(u32 b= hash(k) & bmask;; b= (b + 1) & bmask) {
   const u64* e= &tab[4 * (size_t)b];
   u32 hit= ~0u;
   for(int t= 0; t < 4; ++t) hit= u32(e[t] >> 32) == k ? u32(e[t]) : hit;
   if(hit != ~0u || !e[3]) return hit;
  }
 }
 // z^{out[i]} = c[i] (c は普通の形) を cnt 個 (64 以下) 並べて求める
 void solve(const u32* c, u32 cnt, u32* out) const {
  u32 x[64], r[64], act[64], na= cnt;
  for(u32 i= 0; i < cnt; ++i) x[i]= M.to(c[i]), r[i]= 0, act[i]= i;
  while(na)
   for(u32 k= 0; k < na;) {
    const u32 i= act[k], v= look(M.norm(x[i]));
    if(v != ~0u) {
     out[i]= r[i] + v, act[k]= act[--na];
     continue;
    }
    x[i]= M.mul(x[i], step), r[i]+= B, ++k;
   }
 }
};

// 法 p、原始根 g の log の表 (添字 1..lim) を作る。ft は FareyTable::build(p) のあとのもの。
inline void build_log(u32 p, u32 g, u32 lim, const Mont& M, const FareyTable& ft, u32* dl) {
 const u32 pm1= p - 1, halfp= p / 2;
 auto addm= [pm1](u32 a, u32 b) {  // (a + b) mod (p - 1)、a, b < p - 1
  const u32 t= a + b - pm1;
  return t + (pm1 & u32(i32(t) >> 31));
 };
 auto negm= [pm1](u32 a) { return a ? pm1 - a : 0; };
 u32 S= u32(std::sqrt(double(p)));
 while(u64(S) * S < p) ++S;  // S = ceil(sqrt(p))
 std::vector<u32> spf(S + 1, 0), primes;
 primes.reserve(3600);
 for(u32 i= 2; i <= S; ++i) {
  if(!spf[i]) spf[i]= i, primes.push_back(i);
  for(u32 q: primes) {
   if(q * i > S) break;
   spf[q * i]= q;
   if(q == spf[i]) break;
  }
 }
 // 1 段目: 最初の K1 個の素数の log を Pohlig-Hellman で
 {
  std::vector<std::pair<u32, u32>> fac;
  u32 m= pm1;
  for(u32 q: primes) {
   if(u64(q) * q > m) break;
   if(m % q == 0) {
    u32 e= 0;
    do ++e, m/= q;
    while(m % q == 0);
    fac.emplace_back(q, e);
   }
  }
  if(m > 1) fac.emplace_back(m, 1);
  const u32 ginv= u32(inv_gcd<u32>(g, p).second);
  std::array<u32, K1> ans{};
  u32 mod= 1;
  for(auto [q, e]: fac) {
   assert(M.powi(g, pm1 / q) != 1);  // g は原始根
   u32 qe= 1;
   for(u32 i= 0; i < e; ++i) qe*= q;
   const u32 ee= pm1 / qe, gg= M.powi(ginv, ee);  // gg は位数 qe の部分群の生成元の逆元
   const Bsgs bs(M, M.powi(g, pm1 / q), q, q < 100 ? q : u32(std::sqrt(double(q) * K1 / 2)));
   const u32 iv= u32(inv_gcd<u32>(mod % qe, qe).second);
   std::array<u32, K1> h, x, c, d;
   for(u32 i= 0; i < K1; ++i) h[i]= M.powi(primes[i], ee), x[i]= 0;
   u32 pe= qe, mul= 1;
   for(u32 j= 0; j < e; ++j) {  // q 進の桁を下から。桁ごとに K1 個を並べて引く
    pe/= q;
    for(u32 i= 0; i < K1; ++i) c[i]= M.powi(u32(u64(h[i]) * M.powi(gg, x[i]) % p), pe);
    bs.solve(c.data(), K1, d.data());
    for(u32 i= 0; i < K1; ++i) x[i]+= d[i] * mul;
    mul*= q;
   }
   for(u32 i= 0; i < K1; ++i) ans[i]+= mod * u32(u64((x[i] + qe - ans[i] % qe) % qe) * iv % qe);  // CRT
   mod*= qe;
  }
  for(u32 i= 0; i < K1; ++i) dl[primes[i]]= ans[i];
 }
 // 2 段目: S までの残りの素数と、SM 以下の素数の冪を掛けた smooth な数
 {
  const u32 cinvm= M.pow(M.to(u32(inv_gcd<u32>(g, p).second)), WK), wk= WK % pm1;  // c^{-1} (Montgomery 形)
  std::vector<u32> smooth{1};
  smooth.reserve(1 << 14);
  std::unique_ptr<Bsgs> fallback;
  for(u32 q: primes) {
   if(!dl[q]) {
    u32 h= q, t= 0;
    for(;; ++t) {
     const u32 f= ft.at(h), den= f & 0xffff;
     const i32 num= i32(den * h - (f >> 16) * p);
     const u32 an= u32(num < 0 ? -num : num);
     if((den == 1 || dl[den]) && (an == 1 || dl[an])) {
      dl[q]= addm(addm(addm(dl[an], num < 0 ? halfp : 0), negm(dl[den])), u32(u64(t) * wk % pm1));
      break;
     }
     if(t >= 4096) {  // 歩みが伸びすぎたら、その素数だけ BSGS で解く
      if(!fallback) fallback.reset(new Bsgs(M, g, pm1, u32(std::sqrt(double(pm1))) + 1));
      fallback->solve(&q, 1, &dl[q]);
      break;
     }
     h= M.norm(M.mul(h, cinvm));  // h c^{-1} (h は普通の形)
    }
   }
   if(q > SM) continue;
   smooth.erase(std::remove_if(smooth.begin(), smooth.end(), [&](u32 v) { return v > lim / q; }), smooth.end());
   for(size_t j= 0, nn= smooth.size(); j < nn; ++j) {
    u32 prev= smooth[j], ns= prev * q;
    do {
     if(ns <= lim / q) smooth.push_back(ns);
     dl[ns]= addm(dl[prev], dl[q]);
     prev= ns, ns*= q;
    } while(prev <= lim / q);
   }
  }
 }
 // 3 段目: S までの合成数
 for(u32 i= 2; i <= S; ++i)
  if(!dl[i]) dl[i]= addm(dl[i / spf[i]], dl[spf[i]]);
 // 4 段目: S より大きい i。p = q i + r (r < i、q < i)。i が 1 増えると q は高々 1 減る。
 u32 i= S + 1, q= p / i, r= p - q * i, c6= i % 6;
 const u32 l2= dl[2], l3= dl[3];
 for(; i <= lim; ++i) {
  if(c6 % 2 == 0) dl[i]= addm(l2, dl[i >> 1]);
  else if(c6 == 3) dl[i]= addm(l3, dl[u32(u64(i) * 0xAAAAAAABu >> 33)]);
  else dl[i]= addm(addm(dl[r], halfp), negm(dl[q]));
  c6= c6 == 5 ? 0 : c6 + 1;
  if(r >= q) r-= q;
  else r+= i + 1 - q, --q;
 }
}

// p - 1 の素因数 q ごとに g^{(p-1)/q} != 1 を確かめる。p は 3 以上の素数。
inline bool is_primitive_root(u32 p, u32 g) {
 u32 m= p - 1;
 auto pow_mod= [p](u64 b, u64 e) {
  u64 r= 1;
  for(; e; e>>= 1, b= b * b % p)
   if(e & 1) r= r * b % p;
  return u32(r);
 };
 for(u32 q= 2; u64(q) * q <= m; ++q)
  if(m % q == 0) {
   if(pow_mod(g, (p - 1) / q) == 1) return false;
   do m/= q;
   while(m % q == 0);
  }
 return m == 1 || pow_mod(g, (p - 1) / m) != 1;
}
}  // namespace farey_mod_internal

// 素数 p (< 2^30) の逆元を O(1) で返す。p が素数であることは確かめない。
class FareyInverse {
 using u32= farey_mod_internal::u32;
 using i32= farey_mod_internal::i32;
 u32 p= 0, lim= 0;
 bool direct= false;
 farey_mod_internal::Mont M;
 farey_mod_internal::FareyTable ft;
 std::vector<u32> inv_tab;
public:
 explicit FareyInverse(unsigned p_) {
  using namespace farey_mod_internal;
  assert(2 <= p_ && p_ < (1u << 30));
  p= p_, direct= p_ < DIRECT;
  if(p_ == 2) {
   inv_tab.assign(2, 0), inv_tab[1]= 1;
   return;
  }
  M= Mont(p_);
  if(direct) {
   inv_tab.assign(p_, 0), inv_tab[1]= 1;
   for(u32 i= 2; i < p_; ++i) inv_tab[i]= u32(p_ - u64(p_ / i) * inv_tab[p_ % i] % p_);
   return;
  }
  ft.build(p_), lim= ft.lim;
  inv_tab.assign(lim + 1, 0), inv_tab[1]= 1;
  for(u32 i= 2; i <= lim; ++i) inv_tab[i]= u32(p_ - u64(p_ / i) * inv_tab[p_ % i] % p_);
  for(u32 i= 1; i <= lim; ++i) inv_tab[i]= M.to(inv_tab[i]);
 }
 // x^{-1} (1 <= x < p)
 [[gnu::always_inline]] u32 inv(u32 x) const {
  using namespace farey_mod_internal;
  assert(1 <= x && x < p);
  if(direct) return inv_tab[x];
  const u32 f= ft.at(x), den= f & 0xffff;
  const i32 num= i32(den * x - (f >> 16) * p);
  const u32 s= u32(num >> 31), an= (u32(num) ^ s) - s;
  const u32 r= M.norm(M.mul(den, inv_tab[an]));
  return num < 0 ? p - r : r;
 }
};

// 素数 p (< 2^30) の冪を O(1) で返す。p が素数であることは確かめない。
class FareyPow {
 using u32= farey_mod_internal::u32;
 using i32= farey_mod_internal::i32;
 using u64= farey_mod_internal::u64;
 using u128= farey_mod_internal::u128;
 u32 p= 0, pm1= 0, halfp= 0, lim= 0;
 u64 recip= 0;  // floor(2^64 / (p - 1))
 bool direct= false;
 farey_mod_internal::Mont M;
 farey_mod_internal::FareyTable ft;
 std::vector<u32> dl;
 std::vector<u32> pow0, pow1;
 [[gnu::always_inline]] u32 log_of(u32 a) const {
  using namespace farey_mod_internal;
  if(direct) return dl[a];
  const u32 f= ft.at(a), den= f & 0xffff;
  const i32 num= i32(den * a - (f >> 16) * p);
  const u32 s= u32(num >> 31), an= (u32(num) ^ s) - s;
  u32 r= dl[an] + (halfp & s) + pm1 - dl[den];
  if(r >= pm1) r-= pm1;
  if(r >= pm1) r-= pm1;
  return r;
 }
 // x < 2^60 を法 p - 1 に落とす。割り算の代わりに floor(2^64 / (p - 1)) を掛けて上位を取る
 // (誤差は 1 未満なので、q は floor(x / (p - 1)) かその 1 つ下で、1 回引けば収まる)。
 [[gnu::always_inline]] u32 reduce_mod_pm1(u64 x) const {
  const u64 r= x - u64((u128)x * recip >> 64) * pm1;
  return u32(r >= pm1 ? r - pm1 : r);
 }
 // g が 0 なら原始根を求める。g は 0 か、2 <= g < p の原始根。
 void setup(u32 g) {
  using namespace farey_mod_internal;
  assert(2 <= p && p < (1u << 30));
  pow0.assign(1u << POW_BITS, 0), pow1.assign(1u << POW_BITS, 0);
  if(p == 2) {
   direct= true, dl.assign(2, 0), pow0[0]= pow1[0]= 1;
   return;
  }
  if(g) {
   assert(2 <= g && g < p);
   assert(is_primitive_root(p, g) && "FareyPow: g が原始根でない");
  } else {
   g= primitive_root(p);
  }
  recip= u64(((u128)1 << 64) / pm1);
  M= Mont(p);
  if(direct) {
   dl.assign(p, 0);
   u32 x= 1;
   for(u32 e= 0; e < pm1; ++e) dl[x]= e, x= u32(u64(x) * g % p);
  } else {
   ft.build(p), lim= ft.lim;
   dl.assign(lim + 1, 0);
   build_log(p, g, lim, M, ft, dl.data());
  }
  // pow0 は Montgomery 形 (g^i R)、pow1 は普通の形 (g^{j 2^15})。積は M.mul 1 回で普通の形になる。
  const u32 gm= M.to(g);
  pow0[0]= M.r1;
  for(u32 i= 1; i < (1u << POW_BITS); ++i) pow0[i]= M.mul(pow0[i - 1], gm);
  const u32 g15= M.mul(pow0[(1u << POW_BITS) - 1], gm);  // g^{2^15} (Montgomery 形)
  u32 cur= M.r1;
  for(u32 j= 0; j < (1u << POW_BITS); ++j) pow1[j]= M.from(cur), cur= M.mul(cur, g15);
 }
public:
 explicit FareyPow(unsigned p_): p(p_), pm1(p_ - 1), halfp(p_ / 2), direct(p_ < farey_mod_internal::DIRECT) { setup(0); }
 // 原始根 g を渡す形。g が原始根であることは構築子で確かめる (assert)。
 FareyPow(unsigned p_, unsigned g_): p(p_), pm1(p_ - 1), halfp(p_ / 2), direct(p_ < farey_mod_internal::DIRECT) { setup(g_); }
 // a^e mod p (0 <= a < p、e は 64 bit の任意の値)
 [[gnu::always_inline]] u32 pow(u32 a, unsigned long long e) const {
  using namespace farey_mod_internal;
  assert(a < p);
  if(a == 0) return e ? 0 : 1;
  if(a == 1) return 1;
  if(e == 0) return 1;
  if(e >= pm1) {
   if(e >> 32) e%= pm1;
   else {
    const u64 r= u64(e) - u64((u128)e * recip >> 64) * pm1;
    e= r >= pm1 ? r - pm1 : r;
   }
  }
  const u32 x= reduce_mod_pm1(u64(e) * log_of(a));
  return M.norm(M.mul(pow0[x & POW_MASK], pow1[x >> POW_BITS]));
 }
};
