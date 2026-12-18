#pragma once
#include "neo/base/core/util/simd.hpp"
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/linalg/Matrix.hpp"
// 行列 A (n × n) のパーマネント perm(A) = Σ_{σ ∈ S_n} ∏_{i=0}^{n-1} a[i][σ(i)] を返す。n = 0 なら 1。
// 値の型 T は和と積と 0 と 1 を持つ半環 (ZMod、long long、double など)。
// T が ZMod 以外か法が偶数の ZMod なら、列の部分集合の bit DP で求める。dp[S] を「行 0..|S|-1 を列 S に
// 1 対 1 に割り当てる重みの和」とすると、dp[S] = Σ_{j ∈ S} dp[S \ {j}] a[|S|-1][j] で、答えは dp[全列]。
// 引き算を使わないので半環で通り、積の回数は n 2^{n-1} で Ryser のおよそ半分。作業領域は 2^n 個の T。
// 途中の値は |S|! max|a|^|S| 以下なので、0 と 1 の行列なら n <= 20 でも long long に収まる (Ryser の積は
// 途中で n^n まで育つ)。0 以上の行列なら項がすべて正で、打ち消しの誤差が出ない。
// ZMod で法が奇数なら、Ryser の式 perm(A) = (-1)^n Σ_S (-1)^{|S|} ∏_i Σ_{j ∈ S} a[i][j] を AVX2 で回す。
// 列を下の s 列 (s = min(4, n)) と上の残りに分け、下の部分集合を Gray 符号の順に並べて 4 個ずつ 4 本の u64 の
// 列に載せる。上の部分集合も Gray 符号の順に見て、上の和 base[i] に下の和を足したものを各行の掛ける数として
// 4 個の積を取り、符号 (+ − + −) 付きで足す。隣り合う下の部分集合は 1 bit しか違わないので、その符号は交互に
// なる。値は Montgomery の表現 (x 2^32 mod M) で持ち、vpmuludq と Montgomery の還元で積を取る。積は 2M 未満の
// まま回し、最後に 1 回だけ M を引く。下の部分集合 16 個は 4 本の積の鎖に分けて同時に回す (prod16)。
// 作業領域は O(n^2 + n 2^s) (s <= 4)。n の上限は 25 (bit DP の 2^n 個の T に合わせる)。
namespace permanent_internal {
using u32= unsigned;
using u64= unsigned long long;
// ZMod の法が奇数のときの AVX2 の定数。M1 は 64 bit の列の下の 32 bit に M (上の 32 bit は 0) を並べる。
struct SimdConsts {
 __m256i M1, NIV, R;
 u32 niv;
 explicit SimdConsts(u32 m): M1(_mm256_set1_epi64x((long long)m)) {
  u32 x= m;
  for(int i= 0; i < 5; ++i) x*= 2 - m * x;
  niv= u32(-x);
  NIV= _mm256_set1_epi64x((long long)niv);
  R= _mm256_set1_epi64x((long long)u32((u64(1) << 32) % m));
 }
};
// 4 本の列の値 (各 64 bit の列の下の 32 bit) を、符号 + − + − を付けて足して M 未満で返す。
// 前半の 2 列と後半の 2 列の同じ位置を足すと、下の 32 bit は和 (< 2M) のまま、上の 32 bit は使わない。
[[gnu::always_inline]] inline u32 hsum4(__m256i acc, u32 m) {
 const __m128i s= _mm_add_epi64(_mm256_castsi256_si128(acc), _mm256_extracti128_si256(acc, 1));
 const u32 e= (u32)_mm_cvtsi128_si32(s), o= (u32)_mm_cvtsi128_si32(_mm_unpackhi_epi64(s, s));
 const u32 eo= e >= m ? e - m : e, oo= o >= m ? o - m : o;
 return eo >= oo ? eo - oo : eo + m - oo;
}
// 1 組 (4 個の下の部分集合) の積を取り、符号付きの和を M 未満で返す。a は 2M 未満で持つ (最後に 1 回だけ M を引く)。
// 積のあと 64 bit の列の上の 32 bit を下へ移すのに、vpsrlq ではなく vpshufd 0xF5 を使う。vpsrlq だと、上の 32 bit が 0 と
// 分かっているためか LLVM が vpmuludq を 64 bit の掛け算に展開して命令が 4 本増える。移したあとの上の 32 bit は
// vpmuludq が読まないので、何が入っていてもよい。
[[gnu::always_inline]] inline u32 prod4(const u64* __restrict low, const u32* __restrict base, int n, int L, int g, const SimdConsts& k, u32 m) {
 __m256i a= k.R;
 for(int i= 0; i < n; ++i) {
  const __m256i v= _mm256_add_epi64(_mm256_loadu_si256((const __m256i*)(low + std::size_t(i) * L + 4 * g)), _mm256_set1_epi32((int)base[i]));
  const __m256i p= _mm256_mul_epu32(a, v);
  const __m256i t= _mm256_mul_epu32(p, k.NIV);
  const __m256i u= _mm256_add_epi64(p, _mm256_mul_epu32(t, k.M1));
  a= _mm256_shuffle_epi32(u, 0xF5);
 }
 a= _mm256_min_epu32(a, _mm256_sub_epi32(a, k.M1));
 return hsum4(a, m);
}
// 2 組 (8 個の下の部分集合) を並べて回す (積の依存の鎖を 2 本にして待ち時間を隠す)。
[[gnu::always_inline]] inline u32 prod8(const u64* __restrict low, const u32* __restrict base, int n, int L, int g, const SimdConsts& k, u32 m) {
 __m256i a0= k.R, a1= k.R;
 for(int i= 0; i < n; ++i) {
  const __m256i b= _mm256_set1_epi32((int)base[i]);
  const u64* row= low + std::size_t(i) * L + 4 * g;
  const __m256i v0= _mm256_add_epi64(_mm256_loadu_si256((const __m256i*)row), b);
  const __m256i v1= _mm256_add_epi64(_mm256_loadu_si256((const __m256i*)(row + 4)), b);
  const __m256i p0= _mm256_mul_epu32(a0, v0), p1= _mm256_mul_epu32(a1, v1);
  const __m256i t0= _mm256_mul_epu32(p0, k.NIV), t1= _mm256_mul_epu32(p1, k.NIV);
  const __m256i u0= _mm256_add_epi64(p0, _mm256_mul_epu32(t0, k.M1));
  const __m256i u1= _mm256_add_epi64(p1, _mm256_mul_epu32(t1, k.M1));
  a0= _mm256_shuffle_epi32(u0, 0xF5), a1= _mm256_shuffle_epi32(u1, 0xF5);
 }
 a0= _mm256_min_epu32(a0, _mm256_sub_epi32(a0, k.M1));
 a1= _mm256_min_epu32(a1, _mm256_sub_epi32(a1, k.M1));
 const u32 d= hsum4(a0, m) + hsum4(a1, m);
 return d >= m ? d - m : d;
}
// 4 組 (16 個の下の部分集合、L = 16) を同時に回す。積の鎖を 4 本にして待ち時間を隠す。
[[gnu::always_inline]] inline u32 prod16(const u64* __restrict low, const u32* __restrict base, int n, const SimdConsts& k, u32 m) {
 __m256i a0= k.R, a1= k.R, a2= k.R, a3= k.R;
 for(int i= 0; i < n; ++i) {
  const __m256i b= _mm256_set1_epi32((int)base[i]);
  const u64* row= low + std::size_t(i) * 16;
  const __m256i v0= _mm256_add_epi64(_mm256_loadu_si256((const __m256i*)row), b);
  const __m256i v1= _mm256_add_epi64(_mm256_loadu_si256((const __m256i*)(row + 4)), b);
  const __m256i v2= _mm256_add_epi64(_mm256_loadu_si256((const __m256i*)(row + 8)), b);
  const __m256i v3= _mm256_add_epi64(_mm256_loadu_si256((const __m256i*)(row + 12)), b);
  const __m256i p0= _mm256_mul_epu32(a0, v0), p1= _mm256_mul_epu32(a1, v1);
  const __m256i p2= _mm256_mul_epu32(a2, v2), p3= _mm256_mul_epu32(a3, v3);
  const __m256i t0= _mm256_mul_epu32(p0, k.NIV), t1= _mm256_mul_epu32(p1, k.NIV);
  const __m256i t2= _mm256_mul_epu32(p2, k.NIV), t3= _mm256_mul_epu32(p3, k.NIV);
  const __m256i u0= _mm256_add_epi64(p0, _mm256_mul_epu32(t0, k.M1));
  const __m256i u1= _mm256_add_epi64(p1, _mm256_mul_epu32(t1, k.M1));
  const __m256i u2= _mm256_add_epi64(p2, _mm256_mul_epu32(t2, k.M1));
  const __m256i u3= _mm256_add_epi64(p3, _mm256_mul_epu32(t3, k.M1));
  a0= _mm256_shuffle_epi32(u0, 0xF5), a1= _mm256_shuffle_epi32(u1, 0xF5);
  a2= _mm256_shuffle_epi32(u2, 0xF5), a3= _mm256_shuffle_epi32(u3, 0xF5);
 }
 a0= _mm256_min_epu32(a0, _mm256_sub_epi32(a0, k.M1));
 a1= _mm256_min_epu32(a1, _mm256_sub_epi32(a1, k.M1));
 a2= _mm256_min_epu32(a2, _mm256_sub_epi32(a2, k.M1));
 a3= _mm256_min_epu32(a3, _mm256_sub_epi32(a3, k.M1));
 u32 d= hsum4(a0, m) + hsum4(a1, m);
 if(d >= m) d-= m;
 u32 e= hsum4(a2, m) + hsum4(a3, m);
 if(e >= m) e-= m;
 d+= e;
 return d >= m ? d - m : d;
}
// A は n × n の ZMod の行列で、法は奇数。n >= 1。
template <class Z> u32 zmod_odd(const Matrix<Z>& A) {
 const int n= A.h;
 if(n == 1) return A[0][0].val();
 const u32 M= Z::mod();
 const u32 R= u32((u64(1) << 32) % M);
 const SimdConsts k(M);
 std::vector<u32> cols(std::size_t(n) * n);  // 列ごとに M 未満の Montgomery の表現 (x R mod M)
 for(int j= 0; j < n; ++j)
  for(int i= 0; i < n; ++i) cols[std::size_t(j) * n + i]= u32(u64(A[i][j].val()) * R % M);
 const u32 s= n < 4 ? u32(n) : 4u, L= 1u << s;
 const int nu= n - int(s), ng= int(L >> 2);
 std::vector<u64> low(std::size_t(n) * L);  // 下の列の部分集合の和 (Gray 符号の順、下の 32 bit)
 for(int i= 0; i < n; ++i) {
  u64* li= low.data() + std::size_t(i) * L;
  u32 cur= 0;
  li[0]= 0;
  for(u32 t= 1; t < L; ++t) {
   const int j= __builtin_ctz(t);
   const u32 x= cols[std::size_t(j) * n + i];
   if((t ^ (t >> 1)) >> j & 1) {
    cur+= x;
    if(cur >= M) cur-= M;
   } else cur= cur >= x ? cur - x : cur + M - x;
   li[t]= cur;
  }
 }
 std::vector<u32> base(n, 0);
 u32 total= 0;
 const u32 NU= 1u << nu;
 for(u32 u= 0; u < NU; ++u) {
  if(u) {
   const int jb= __builtin_ctz(u);
   const u32* c= cols.data() + std::size_t(int(s) + jb) * n;
   if((u ^ (u >> 1)) >> jb & 1) {
    for(int i= 0; i < n; ++i) {
     const u32 v= base[i] + c[i];
     base[i]= v >= M ? v - M : v;
    }
   } else {
    for(int i= 0; i < n; ++i) {
     const u32 x= c[i];
     base[i]= base[i] >= x ? base[i] - x : base[i] + M - x;
    }
   }
  }
  u32 su= 0;
  if(ng == 1) su= prod4(low.data(), base.data(), n, int(L), 0, k, M);
  else if(ng == 4) su= prod16(low.data(), base.data(), n, k, M);
  else
   for(int g= 0; g < ng; g+= 2) {
    su+= prod8(low.data(), base.data(), n, int(L), g, k, M);
    if(su >= M) su-= M;
   }
  if(u & 1) total= total >= su ? total - su : total + M - su;
  else {
   total+= su;
   if(total >= M) total-= M;
  }
 }
 // total は Montgomery の表現 (答え R)。1 を掛けて戻し、(-1)^n を掛ける。
 u32 t= total * k.niv;
 u32 res= u32((u64(total) + u64(t) * M) >> 32);
 if(res >= M) res-= M;
 if(n & 1) res= res ? M - res : 0;
 return res;
}
// 列の部分集合の bit DP。T は半環 (和と積と 0 と 1)。
template <class T> T bitdp(const Matrix<T>& A) {
 using M= typename Matrix<T>::M;
 const int n= A.h;
 const u32 N= 1u << n;
 std::vector<T> dp(N, M::zero());
 dp[0]= M::one();
 for(u32 S= 1; S < N; ++S) {
  const int r= __builtin_popcount(S) - 1;
  const T* row= A[r];
  T acc= M::zero();
  for(u32 t= S; t; t&= t - 1) {
   const int j= __builtin_ctz(t);
   acc= M::add(acc, M::mul(dp[S ^ (1u << j)], row[j]));
  }
  dp[S]= acc;
 }
 return dp[N - 1];
}
}
template <class T> T permanent(const Matrix<T>& A) {
 assert(A.h == A.w);
 const int n= A.h;
 if(n == 0) return linalg_internal::one<T>();
 assert(n <= 25);
 if constexpr(linalg_internal::is_zmod_v<T>) {
  if(T::mod() & 1) return T::raw(permanent_internal::zmod_odd(A));
 }
 return permanent_internal::bitdp(A);
}
