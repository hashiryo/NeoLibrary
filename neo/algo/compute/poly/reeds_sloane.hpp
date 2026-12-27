#pragma once
#include <algorithm>
#include <cassert>
#include <type_traits>
#include <vector>
#include "neo/base/core/nt/factors.hpp"
#include "neo/base/core/nt/inv_gcd.hpp"
#include "neo/base/core/nt/mod64.hpp"
// Reeds–Sloane の算法。列 a_0, ..., a_{n-1} (各 a_i は 0 <= a_i < m) について、m を法として
// a_i = Σ_{j=1}^{d} c_j a_{i-j} (d ≤ i < n) を満たす最短の c_1, ..., c_d を求める。m は合成数でよい。
// Berlekamp–Massey は体の上でしか使えない (0 でない元で割る) のに対する、法が一般の環のときの算法。
//
// m = Π p_j^{e_j} と素因数分解し、素数べき p_j^{e_j} ごとに解いて、係数ごとに中国剰余定理でまとめる。
// 素数べきの解き方は、p 進付値ごとに列 (L_j, Q_j) を e 本持ち、Δ_j = [x^n] Q_j S の p 進付値を見て
// B (Berlekamp–Massey の補助の多項式) を使い分ける (AtCoder のアルゴリズム講座「線形漸化式の復元
// (mod m)」の擬似コードのとおり)。時間は O(n^2 E + n E log m)、E = Σ e_j。記憶は O(n E)。
// 返す列は Berlekamp–Massey と同じ並び (c[0] が c_1)。法が素数なら同じ最短の漸化式になる。合成数の法
// では最短の解が複数あることがあるが、この算法の返すものは擬似コードどおりで一意に決まる。
namespace reeds_sloane_internal {
using u64= unsigned long long;
using u128= unsigned __int128;

// 素数べき p^e を法とする復元。Q (長さ L + 1、定数項 1) を返し、L を l に書く。
inline std::vector<u64> solve_prime_power(const std::vector<u64>& a, u64 p, int e, u64 pe, int& l) {
 const int n= int(a.size());
 const Div2By1Mod64 md(pe);
 const bool small= pe < (u64(1) << 32);  // 積が 64 bit に収まる
 // 64 bit の和に足してもあふれない項数 (小さい法では 1 回の還元で済む)
 const u64 chunk= small ? ~u64(0) / ((pe - 1) * (pe - 1)) : 0;
 // 列を法 pe に直しておく (元の列は m 未満で、積が 64 bit に収まらないことがある)
 std::vector<u64> ar(n);
 for(int i= 0; i < n; ++i) ar[i]= a[i] % pe;
 // 各 j の多項式は長さ n + 1 のバッファに持ち、先頭 L[j] + 1 項を使う。B[j] は前回 L[j] が
 // 伸びたときの Q[k] の控え。バッファを先に取っておくと、控えの写しが realloc なしの memcpy になる
 // (作り直す形だと、写しの確保と解放が時間の大半を占めた)。
 std::vector<std::vector<u64>> Q(e, std::vector<u64>(n + 1)), B(e, std::vector<u64>(n + 1)), old(e, std::vector<u64>(n + 1));
 std::vector<int> L(e, 0), Lb(e, 0), nb(e, -1);
 std::vector<u64> tbi(e, 1);  // t_B の逆元 (Q の更新で掛ける)
 for(int j= 0; j < e; ++j) Q[j][0]= 1;
 for(int j= 1; j < e; ++j) Q[j][0]= Q[j - 1][0] * p;
 std::vector<u64> t(e);
 std::vector<int> u(e), ln(e);
 std::vector<char> hold(e, 0), qmod(e, 0);
 std::vector<int> used;
 for(int i= 0; i < n; ++i) {
  // Δ_j = [x^i] Q[j] S
  const u64* ap= ar.data() + i;
  for(int j= 0; j < e; ++j) {
   const u64* q= Q[j].data();
   const int len= L[j] + 1 < i + 1 ? L[j] + 1 : i + 1;
   u64 d= 0;
   if(small) {
    // 積が 64 bit に収まるので、64 bit にためて、あふれる前に法で還元する。
    u64 acc= 0;
    for(int k= 0; k < len;) {
     const int step= int(std::min<u64>(len - k, chunk));
     for(const int end= k + step; k < end; ++k) acc+= q[k] * ap[-k];
     acc%= pe;
    }
    d= acc;
   } else {
    for(int k= 0; k < len; ++k) d= md.plus(d, md.mul(q[k], ap[-k]));
   }
   if(d == 0) u[j]= e, t[j]= 1;
   else if(p == 2) {
    const int v= __builtin_ctzll(d);
    u[j]= v, t[j]= d >> v;
   } else {
    int v= 0;
    u64 x= d;
    for(; x % p == 0; x/= p) ++v;
    u[j]= v, t[j]= x;
   }
  }
  // 新しい長さ。前の L と、控え B[k] の側からの下限の大きいほう。
  for(int j= 0; j < e; ++j) {
   if(u[j] == e) ln[j]= L[j];
   else {
    const int k= e - 1 - u[j];
    ln[j]= nb[k] < 0 ? i + 1 : (L[j] > Lb[k] + i - nb[k] ? L[j] : Lb[k] + i - nb[k]);
   }
   qmod[j]= u[j] != e && nb[e - 1 - u[j]] >= 0;  // この回 Q[j] を書き換えるか
  }
  // B の更新が読む Q[k] のうち、この回書き換えるものだけ控える。
  for(int j= 0; j < e; ++j) {
   if(L[j] >= ln[j]) continue;
   const int k= e - 1 - u[j];
   if(qmod[k] && !hold[k]) std::copy_n(Q[k].data(), L[k] + 1, old[k].data()), hold[k]= 1, used.push_back(k);
  }
  // Q[j] -= (t_j / t_B[k]) x^(i - n_B[k]) B[k] (B はこの回の前のもの)
  // 掛ける数 c は B[k] の要素すべてに同じなので、Shoup の方法で掛ける。c を 2^64 倍して pe で
  // 割った商 cs を先に持ち、c x の商を cs x の上 64 bit で見積もって、c x - q pe を 64 bit で作る
  // (0 <= c x - q pe < 2 pe なので、pe を 1 回引き直せばよい)。引き直しは、上位の bit をマスクに
  // 変えて分岐も条件付きの移動も残さない (x86 の Clang は、比べる形の if も、pe & (0 - 条件) の
  // 形も、当たり外れの多い分岐に直した。1 要素あたり 30 周期ほどかかっていた)。
  // pe > 2^63 のときは 2 pe が 64 bit に収まらないので、Div2By1Mod64 に回す。
  for(int j= 0; j < e; ++j) {
   if(u[j] == e) continue;
   const int k= e - 1 - u[j];
   if(nb[k] < 0) continue;
   const u64 c= md.mul(t[j], tbi[k]);
   const int sh= i - nb[k], bl= Lb[k] + 1;
   u64* q= Q[j].data() + sh;
   const u64* b= B[k].data();
   if(pe < (u64(1) << 63)) {
    const u64 cs= u64((u128(c) << 64) / pe);
    for(int x= 0; x < bl; ++x) {
     const u64 bx= b[x];
     u64 r= c * bx - u64((u128(cs) * bx) >> 64) * pe;
     r-= pe;
     r+= pe & (0 - (r >> 63));
     const u64 v= q[x], d= v - r;
     q[x]= d + (pe & (0 - (d >> 63)));
    }
   } else {
    for(int x= 0; x < bl; ++x) q[x]= md.diff(q[x], md.mul(c, b[x]));
   }
  }
  // 伸びた j には、今の Q[k] と L[k]、t[k] を控える (書き換える k は控えから写す)。
  for(int j= 0; j < e; ++j) {
   if(L[j] >= ln[j]) continue;
   const int k= e - 1 - u[j];
   std::copy_n((hold[k] ? old[k] : Q[k]).data(), L[k] + 1, B[j].data());
   Lb[j]= L[k], nb[j]= i, tbi[j]= inv_mod(t[k], pe);
  }
  for(int k: used) hold[k]= 0;
  used.clear();
  for(int j= 0; j < e; ++j) L[j]= ln[j];
 }
 l= L[0];
 return std::vector<u64>(Q[0].begin(), Q[0].begin() + L[0] + 1);
}
}  // namespace reeds_sloane_internal

// a_i = Σ_{j=1}^{d} c_j a_{i-j} (mod m、d ≤ i < n) を満たす最短の c_1, ..., c_d を返す。
// m は 1 以上で、a_i は 0 <= a_i < m。時間は O(n^2 E + n E log m)、E は m の素因数の指数の和。
template <class T> std::vector<T> reeds_sloane(const std::vector<T>& a, T m) {
 static_assert(std::is_integral_v<T> && sizeof(T) <= 8);
 assert(m >= 1);
 using U= std::make_unsigned_t<T>;
 using namespace reeds_sloane_internal;
 using reeds_sloane_internal::u64;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
 const u64 mu= u64(U(m));
 const int n= int(a.size());
 std::vector<u64> seq(n);
 for(int i= 0; i < n; ++i) {
  if constexpr(std::is_signed_v<T>) assert(a[i] >= 0);
  assert(u64(U(a[i])) < mu);
  seq[i]= u64(U(a[i]));
 }
 if(mu <= 1 || n == 0) return std::vector<T>();
 const Factors f(mu);
 const int E= f.size();
 // 素数べきごとに解き、L をそろえる。
 std::vector<std::vector<u64>> qs(E);
 std::vector<u64> pes(E);
 int L= 0;
 for(int j= 0; j < E; ++j) {
  const auto [p, e]= f[j];
  u64 pe= 1;
  for(int k= 0; k < e; ++k) pe*= p;
  pes[j]= pe;
  int lj;
  qs[j]= solve_prime_power(seq, p, e, pe, lj);
  if(lj > L) L= lj;
 }
 std::vector<T> res(L);
 if(E == 1) {
  const u64 pe= pes[0];
  for(int i= 1; i <= L; ++i) res[i - 1]= T(qs[0][i] ? pe - qs[0][i] : 0);
  return res;
 }
 // x ≡ q_j (mod p_j^{e_j}) を、M_j = m / p_j^{e_j}、c_j = M_j^{-1} mod p_j^{e_j} を先に作って
 // 係数ごとに x = Σ q_j M_j c_j mod m でまとめる (法どうしは互いに素)。
 const Div2By1Mod64 md(mu);
 std::vector<u64> cj(E);
 for(int j= 0; j < E; ++j) {
  const u64 Mj= mu / pes[j];
  cj[j]= md.mul(Mj, inv_mod(Mj % pes[j], pes[j]));
 }
 for(int i= 1; i <= L; ++i) {
  u64 x= 0;
  for(int j= 0; j < E; ++j)
   if(i < int(qs[j].size()) && qs[j][i]) x= md.plus(x, md.mul(qs[j][i], cj[j]));
  res[i - 1]= T(x ? mu - x : 0);
 }
 return res;
}
