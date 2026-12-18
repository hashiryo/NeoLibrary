#pragma once
#include "neo/base/core/util/simd.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <numeric>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/linalg/Matrix.hpp"
#include "neo/algo/compute/linalg/elim_row.hpp"
#include "neo/algo/compute/linalg/solve_common.hpp"
#include "neo/base/core/nt/mont_avx2.hpp"
// 連立一次方程式 A x = b と、A x = 0 の解の空間 (核)。T は体で、ZMod なら法は素数、浮動小数点数なら絶対値が 1e-8 以下の値を
// 0 とみなす。解は、自由な変数 (要のない列) を 0 にした 1 つ。核の基底は、自由な変数 1 つを 1、ほかの自由な変数を 0 にした
// ものを行に並べた行列で返す。
// ZMod は、[A | b] を前進消去し、要の列が作る上三角の行列 T で、自由な列と b の列をまとめて後退代入する (T X = Y)。
// 前進消去は、行を u64 で持ち、要を 8 本ずつ貯めて残りの各行を 1 回だけ読み書きする (遅らせた更新)。積は M^2 < 2^60 なので、
// 2^62 + 2^32 未満の値に 8 本足しても u64 に収まり、足したあとは 2^32 の位を 2^32 mod M に掛けて畳む。後退代入は下から 8 行ずつの
// 組にして、組より下の行の分を 8 行まとめて足す。max(h, w) <= 16 の ZMod とほかの体は、素朴な掃き出し (浮動小数点数は絶対値が
// 最大の要を選ぶ) で簡約した階段の形にする。
// 法が奇数なら、前進消去の要を探す列、要の行、行ごとの掛ける数を AVX2 で 4 個ずつ求める (Elim::run_v、neo/algo/compute/linalg/matrix_rank.hpp の
// eliminate_v と同じ形)。要の行と要の値は本当の値の 2^{-32} 倍になるが、T の各行と Y の行が同じ倍率なので、T X = Y の解は
// 変わらない。行列と要の行は 2 MB 境界の mmap に置いて huge page を頼む (hvec)。
// procon-judge の yosupo-system-of-linear-equations で書き比べた zmod_sle_blk8t を写し、前進消去を zmod_sle_hpv の形にしたもの。
namespace solve_internal {
using u32= unsigned;
using u64= unsigned long long;
constexpr int K= 8;
using elim_row_internal::update_row;
using mont_avx2_internal::Mont;
using mont_avx2_internal::pack_lo;
using solve_common_internal::block_update;
using solve_common_internal::is_zero;
using solve_common_internal::tri_solve;
// n 行 w 列 (w は 4 の倍数) の行列の前進消去。要は列の順に探し、その列で値が 0 でない最初の行を選ぶ (まだ要にしていない行の
// 並び rem は、要を抜くたびに末尾の行で埋める)。a は後ろに 8 個の余りを持つ (run_v が行の後ろを 8 個まで読む)。
template <class Z> struct Elim {
 int n, w;
 linalg_internal::hvec<u64> a;      // n × w。2^62 + 2^32 未満で、その成分と mod M で等しい
 std::vector<int> rem, prow, pcol;  // まだ要にしていない行、要にした行と列 (要にした順)
 std::vector<u32> pval;             // 要の値
 linalg_internal::hvec<u64> U;      // 要の行を M 未満に直したもの (要にした順に w 個ずつ)。要の列を 4 の倍数に切り下げた位置より左は使わない
 Elim(int n, int w): n(n), w(w), a((size_t)n * w + 8), rem(n) { std::iota(rem.begin(), rem.end(), 0); }
 u64* row(int r) { return a.data() + (size_t)r * w; }
 const u64* urow(int t) const { return U.data() + (size_t)t * w; }
 u32 value(int r, int j) const { return Z(a[(size_t)r * w + j]).val(); }
 // 列 [0, lim) で要を探しながら前進消去する。要のない列は飛ばす。
 void run(int lim) {
  const u32 M= Z::mod();
  const u64 R= (u64(1) << 32) % M;
  U.assign((size_t)std::min(n, lim) * w, 0);
  std::vector<u32> F((size_t)n * K), v(n);
  std::vector<u64> zero(w);
  const u64* Ub[K];
  int col= 0;
  while(col < lim && !rem.empty()) {
   int bt= 0;
   for(; bt < K && col < lim && !rem.empty(); ++col) {
    const int nr= rem.size();
    int pi= -1;
    for(int i= 0; i < nr; ++i) {
     const int r= rem[i];
     const u32* fr= &F[(size_t)r * K];
     u64 x= a[(size_t)r * w + col];
     for(int s= 0; s < bt; ++s) x+= u64(fr[s]) * Ub[s][col];
     v[i]= Z(x).val();
     if(pi < 0 && v[i]) pi= i;
    }
    if(pi < 0) continue;
    const int p= rem[pi];
    u64* up= &U[prow.size() * w];
    const u32* fp= &F[(size_t)p * K];
    const u64* ap= row(p);
    for(int j= col & ~3; j < w; ++j) {
     u64 x= ap[j];
     for(int s= 0; s < bt; ++s) x+= u64(fp[s]) * Ub[s][j];
     up[j]= Z(x).val();
    }
    const Z iv= Z::raw(v[pi]).inv();
    for(int i= 0; i < nr; ++i) F[(size_t)rem[i] * K + bt]= (-(Z::raw(v[i]) * iv)).val();
    prow.push_back(p), pcol.push_back(col), pval.push_back(v[pi]);
    Ub[bt++]= up;
    rem[pi]= rem.back(), rem.pop_back();
   }
   if(!bt) break;
   for(int s= bt; s < K; ++s) Ub[s]= zero.data();
   const int jb= col & ~3;
   for(int r: rem) {
    u32* fr= &F[(size_t)r * K];
    for(int s= bt; s < K; ++s) fr[s]= 0;
    u32 any= 0;
    for(int s= 0; s < K; ++s) any|= fr[s];
    if(any) update_row(row(r), Ub, fr, jb, w, R);  // 掛ける数が全部 0 の行 (疎な行列で多い) は飛ばす
   }
  }
 }
 // run と同じ前進消去を、要を探す列、要の行、行ごとの掛ける数を 4 個ずつ求めて行う。法は奇数。選ぶ要は run と同じ。
 // 組の初めに残りの行の次の 8 列を列ごとの配列 C (残りの行の並びの順) に 4 × 4 の転置で写し、要を探す列はそこから読む。
 // 行ごとの掛ける数 F も残りの行の並びの順に列ごとに持ち、要の行を抜くときは末尾の行の分をその位置へ移す。値は Montgomery
 // の還元で M 未満に直し、要の行 U と要の値 pval は本当の値の 2^{-32} 倍、F は 2^32 倍で持つ。
 void run_v(int lim) {
  const u32 M= Z::mod();
  const u64 R= (u64(1) << 32) % M;
  const Mont mt(M);
  const int n4= (n + 3) & ~3;
  U.assign((size_t)std::min(n, lim) * w, 0);
  std::vector<u64> C((size_t)K * n4), zero(w + 8);
  std::vector<u32> F((size_t)K * n4), V(n4);
  const u64* Ub[K];
  auto fill_cache= [&](int c0) {
   const int nr= rem.size();
   for(int i= 0; i < nr; i+= 4) {
    const u64* r0= row(rem[i]) + c0;
    const u64* r1= i + 1 < nr ? row(rem[i + 1]) + c0 : zero.data();
    const u64* r2= i + 2 < nr ? row(rem[i + 2]) + c0 : zero.data();
    const u64* r3= i + 3 < nr ? row(rem[i + 3]) + c0 : zero.data();
    for(int h= 0; h < 8; h+= 4) {
     const __m256i x0= _mm256_loadu_si256((const __m256i*)(r0 + h)), x1= _mm256_loadu_si256((const __m256i*)(r1 + h));
     const __m256i x2= _mm256_loadu_si256((const __m256i*)(r2 + h)), x3= _mm256_loadu_si256((const __m256i*)(r3 + h));
     const __m256i t0= _mm256_unpacklo_epi64(x0, x1), t1= _mm256_unpackhi_epi64(x0, x1);
     const __m256i t2= _mm256_unpacklo_epi64(x2, x3), t3= _mm256_unpackhi_epi64(x2, x3);
     _mm256_storeu_si256((__m256i*)&C[(size_t)(h + 0) * n4 + i], _mm256_permute2x128_si256(t0, t2, 0x20));
     _mm256_storeu_si256((__m256i*)&C[(size_t)(h + 1) * n4 + i], _mm256_permute2x128_si256(t1, t3, 0x20));
     _mm256_storeu_si256((__m256i*)&C[(size_t)(h + 2) * n4 + i], _mm256_permute2x128_si256(t0, t2, 0x31));
     _mm256_storeu_si256((__m256i*)&C[(size_t)(h + 3) * n4 + i], _mm256_permute2x128_si256(t1, t3, 0x31));
    }
   }
  };
  int col= 0;
  while(col < lim && !rem.empty()) {
   int bt= 0, c0= col;
   fill_cache(c0);
   for(; bt < K && col < lim && !rem.empty(); ++col) {
    if(col == c0 + 8) fill_cache(c0= col);
    const int nr= rem.size(), nr4= (nr + 3) & ~3;
    const u64* cc= &C[(size_t)(col - c0) * n4];
    __m256i us[K];
    for(int s= 0; s < bt; ++s) us[s]= _mm256_set1_epi64x(Ub[s][col]);
    int pi= -1;
    for(int i= 0; i < nr4; i+= 4) {
     __m256i x= _mm256_loadu_si256((const __m256i*)(cc + i));
     for(int s= 0; s < bt; ++s) x= _mm256_add_epi64(x, _mm256_mul_epu32(_mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i*)&F[(size_t)s * n4 + i])), us[s]));
     const __m256i y= mt.redc(x);
     _mm_storeu_si128((__m128i*)&V[i], pack_lo(y));
     if(pi < 0) {
      const int nz= ~_mm256_movemask_pd(_mm256_castsi256_pd(_mm256_cmpeq_epi64(y, _mm256_setzero_si256()))) & 15;
      if(nz) pi= i + __builtin_ctz(nz);
     }
    }
    if(pi >= nr) pi= -1;  // 余りの位置 (値は 0) は選ばない
    if(pi < 0) continue;
    const int p= rem[pi];
    u64* up= &U[prow.size() * w];
    {  // 要の行 U[j] = (a[p][j] + sum_s F[s][pi] U[s][j]) 2^{-32} mod M
     __m256i fs[K];
     for(int s= 0; s < bt; ++s) fs[s]= _mm256_set1_epi64x(F[(size_t)s * n4 + pi]);
     const u64* ap= row(p);
     for(int j= col & ~3; j < w; j+= 4) {
      __m256i x= _mm256_loadu_si256((const __m256i*)(ap + j));
      for(int s= 0; s < bt; ++s) x= _mm256_add_epi64(x, _mm256_mul_epu32(_mm256_loadu_si256((const __m256i*)(Ub[s] + j)), fs[s]));
      _mm256_storeu_si256((__m256i*)(up + j), mt.redc(x));
     }
    }
    {  // F[bt][i] = -V[i] c mod M (c = V[pi]^{-1} 2^32)。Shoup の方法で 4 個ずつ。
     const u32 c= (Z::raw(V[pi]).inv() * Z::raw(u32(R))).val(), cs= u32((u64(c) << 32) / M);
     const __m256i Cv= _mm256_set1_epi64x(c), CS= _mm256_set1_epi64x(cs);
     u32* fb= &F[(size_t)bt * n4];
     for(int i= 0; i < nr4; i+= 4) {
      const __m256i vv= _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i*)&V[i]));
      const __m256i q= _mm256_srli_epi64(_mm256_mul_epu32(vv, CS), 32);
      __m256i t= _mm256_sub_epi64(_mm256_mul_epu32(vv, Cv), _mm256_mul_epu32(q, mt.M));  // [0, 2M)
      t= _mm256_min_epu32(t, _mm256_sub_epi32(t, mt.M32));
      t= _mm256_sub_epi32(mt.M32, t);
      t= _mm256_min_epu32(t, _mm256_sub_epi32(t, mt.M32));
      _mm_storeu_si128((__m128i*)(fb + i), pack_lo(t));
     }
    }
    prow.push_back(p), pcol.push_back(col), pval.push_back(V[pi]);
    Ub[bt++]= up;
    const int last= nr - 1;  // 要の行を抜き、末尾の行の分を位置 pi へ移して、末尾を 0 にする
    rem[pi]= rem[last], rem.pop_back();
    for(int s= 0; s < bt; ++s) F[(size_t)s * n4 + pi]= F[(size_t)s * n4 + last], F[(size_t)s * n4 + last]= 0;
    for(int q= 0; q < K; ++q) C[(size_t)q * n4 + pi]= C[(size_t)q * n4 + last], C[(size_t)q * n4 + last]= 0;
   }
   if(!bt) break;
   for(int s= bt; s < K; ++s) Ub[s]= zero.data();
   const int jb= col & ~3, nr= rem.size();
   for(int i= 0; i < nr; ++i) {  // 残りの行の右辺を読むので、最後の組も足す
    u32 f[K], any= 0;
    for(int s= 0; s < K; ++s) any|= (f[s]= s < bt ? F[(size_t)s * n4 + i] : 0);
    if(any) update_row(row(rem[i]), Ub, f, jb, w, R);
   }
   for(int s= 0; s < bt; ++s) std::fill(&F[(size_t)s * n4], &F[(size_t)s * n4] + n4, 0u);
  }
 }
};
// A x = b (b が nullptr なら核だけ) を解く。解がなければ false。sol と ker が nullptr でなければ、特解と核の基底を書く。
template <class Z> bool zmod(const Matrix<Z>& A, const std::vector<Z>* b, std::vector<Z>* sol, Matrix<Z>* ker) {
 const int n= A.h, m= A.w, hb= b != nullptr;
 Elim<Z> e(n, (m + hb + 3) & ~3);
 for(int i= 0; i < n; ++i) {
  u64* row= e.row(i);
  for(int j= 0; j < m; ++j) row[j]= A[i][j].val();
  if(hb) row[m]= (*b)[i].val();
 }
 if(Z::mod() & 1) e.run_v(m);
 else e.run(m);
 if(hb)  // 残りの行は A の部分が 0 なので、b の値が 0 でなければ解がない
  for(int i: e.rem)
   if(e.value(i, m)) return false;
 const int r= e.prow.size();
 std::vector<int> cols;
 if(ker) {
  std::vector<char> isp(m);
  for(int c: e.pcol) isp[c]= 1;
  for(int j= 0; j < m; ++j)
   if(!isp[j]) cols.push_back(j);
 }
 const int nf= cols.size();
 if(sol) cols.push_back(m);
 if(ker) *ker= Matrix<Z>(nf, m);
 if(sol) sol->assign(m, Z());
 if(cols.empty()) return true;
 int wx;
 const auto X= tri_solve(e, cols, wx);
 if(sol)
  for(int t= 0; t < r; ++t) (*sol)[e.pcol[t]]= Z::raw(u32(X[(size_t)t * wx + nf]));
 for(int k= 0; k < nf; ++k) {
  Z* v= (*ker)[k];
  v[cols[k]]= Z::raw(1);
  for(int t= 0; t < r; ++t) {
   const u32 x= u32(X[(size_t)t * wx + k]);
   v[e.pcol[t]]= Z::raw(x ? Z::mod() - x : 0);
  }
 }
 return true;
}
// 体の上の素朴な形。[A | b] を簡約した階段の形にしてから読む。
template <class T> bool field(const Matrix<T>& A, const std::vector<T>* b, std::vector<T>* sol, Matrix<T>* ker) {
 const int n= A.h, m= A.w, W= m + (b != nullptr);
 const T zero= linalg_internal::zero<T>(), one= linalg_internal::one<T>();
 Matrix<T> a(n, W);
 for(int i= 0; i < n; ++i) {
  std::copy(A[i], A[i] + m, a[i]);
  if(b) a[i][m]= (*b)[i];
 }
 std::vector<int> pcol;
 int r= 0;
 for(int c= 0; c < m && r < n; ++c) {
  int p= r;
  if constexpr(std::is_floating_point_v<T>) {
   for(int i= r + 1; i < n; ++i)
    if(std::abs(a[i][c]) > std::abs(a[p][c])) p= i;
  } else
   while(p < n - 1 && a[p][c] == zero) ++p;
  if(is_zero(a[p][c])) continue;
  if(p != r) std::swap_ranges(a[p] + c, a[p] + W, a[r] + c);
  T* pr= a[r];
  const T iv= one / pr[c];
  for(int j= c; j < W; ++j) pr[j]*= iv;
  for(int i= 0; i < n; ++i) {
   if(i == r) continue;
   T* ai= a[i];
   const T f= ai[c];
   if(f == zero) continue;
   for(int j= c; j < W; ++j) ai[j]-= f * pr[j];
  }
  pcol.push_back(c), ++r;
 }
 if(b)
  for(int i= r; i < n; ++i)
   if(!is_zero(a[i][m])) return false;
 if(sol) {
  sol->assign(m, zero);
  for(int t= 0; t < r; ++t) (*sol)[pcol[t]]= a[t][m];
 }
 if(ker) {
  std::vector<char> isp(m);
  for(int c: pcol) isp[c]= 1;
  std::vector<int> fc;
  for(int j= 0; j < m; ++j)
   if(!isp[j]) fc.push_back(j);
  *ker= Matrix<T>(fc.size(), m);
  for(int k= 0; k < (int)fc.size(); ++k) {
   T* v= (*ker)[k];
   v[fc[k]]= one;
   for(int t= 0; t < r; ++t) v[pcol[t]]= zero - a[t][fc[k]];
  }
 }
 return true;
}
template <class T> bool dispatch(const Matrix<T>& A, const std::vector<T>* b, std::vector<T>* sol, Matrix<T>* ker) {
 if constexpr(linalg_internal::is_zmod_v<T>) {
  if(std::max(A.h, A.w) > 16) return zmod(A, b, sol, ker);
 }
 return field(A, b, sol, ker);
}
}
// A x = b の解を 1 つ返す。解がなければ std::nullopt。
template <class T> std::optional<std::vector<T>> solve(const Matrix<T>& A, const std::vector<T>& b) {
 assert((int)b.size() == A.h);
 std::vector<T> x;
 if(!solve_internal::dispatch(A, &b, &x, (Matrix<T>*)nullptr)) return std::nullopt;
 return x;
}
// A x = b の解 1 つと、核の基底 (行に並べた行列) の組を返す。解がなければ std::nullopt。
template <class T> std::optional<std::pair<std::vector<T>, Matrix<T>>> solve_with_kernel(const Matrix<T>& A, const std::vector<T>& b) {
 assert((int)b.size() == A.h);
 std::pair<std::vector<T>, Matrix<T>> r;
 if(!solve_internal::dispatch(A, &b, &r.first, &r.second)) return std::nullopt;
 return r;
}
// A x = 0 の解の空間の基底を行に並べた行列 ((w - rank) × w)。
template <class T> Matrix<T> kernel(const Matrix<T>& A) {
 Matrix<T> k;
 solve_internal::dispatch(A, (const std::vector<T>*)nullptr, (std::vector<T>*)nullptr, &k);
 return k;
}
