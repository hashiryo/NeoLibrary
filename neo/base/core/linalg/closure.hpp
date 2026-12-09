#pragma once
#include <algorithm>
#include <bit>
#include <cstddef>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/algebra/semiring.hpp"
// 半環 M の正方行列の閉包 A* = I ⊕ A ⊕ A² ⊕ … を、n × n の行列 a (行優先、行の間隔 stride >= n) の上でその場で求める。
// 閉包が成り立つ条件の整理は algo-notes の notes/linear-algebra.md。
//   closure<M>(n, a, stride): 条件 2 (どの閉路でも 1 ⊕ c = 1) の閉包。Floyd–Warshall を 2 行ずつ進める。
//   closure_with_cycle<M>(n, a, stride): 条件 3 の閉包。M::star (スカラーの c* = 1 ⊕ c ⊕ c² ⊕ …) を持つ半環だけで使え、
//     対角の star が 1 でない頂点 (MinPlus なら負の閉路) を通る対に、その頂点の star の値を印として置く
//     (MinPlus なら −INF、MaxPlus なら INF)。
// M の書式は neo/base/core/algebra/semiring.hpp の MinPlus や MaxPlus と同じ (T、zero()、one()、add、mul)。
// 内側の j のループは、値が 0 以上 (MaxPlus は 0 以下) の範囲にあるときは和と min (max) の道 (fast_mul) にして vpaddd と
// vpminsd にし、負の値があるときは厳密な mul の道にして vpaddd、vpmaxsd、vpcmpgtd、vblendvps にする。どちらも GCC と clang の
// 自動のベクトル化に乗る (x86 の -S で確認)。和が溢れないために、値は M の範囲にあること。
namespace closure_internal {
using u64= unsigned long long;
// M が行列の積の速い道 (fast_mul と、値の範囲を調べる fast_one_sided) を持つか。MinPlus と MaxPlus が持つ。
template <class M> constexpr bool has_fast= requires(const typename M::T* p, typename M::T x, std::size_t n) {
 M::fast_mul(x, x);
 M::fast_one_sided(p, n);
};
// a の n × n (行の間隔 stride) の値が、すべて 0 以上 INF 以下 (MaxPlus は −INF 以上 0 以下) か。
template <class M> bool all_one_sided(const typename M::T* a, int n, std::size_t stride) {
 if constexpr(has_fast<M>)
  for(int i= 0; i < n; ++i)
   if(!M::fast_one_sided(a + std::size_t(i) * stride, std::size_t(n))) return false;
 return true;
}
// 1 行分 a[i][*] ⊕= a[i][k] ⊗ a[k][*]。FAST は、値が 0 以上 (MaxPlus は 0 以下) の範囲にあるので和 (fast_mul) でよいこと。
// 範囲の外では、和が INF + 負の値 = INF を下回るので、厳密な mul を使う。
// di と dk は重ならない (i != k) ことを __restrict で伝える。展開すると clang は restrict を落として「行どうしが
// 重なりうる」とみなし、実行時の重なりの判定が付いて、同じ行列の行どうしでは毎回そちらに落ちてベクトル化されない
// (手元の arm で 5 倍遅かった)。noinline にすると restrict が効いて、2 つの行が別の配列でも同じ配列でもベクトル化される。
// 呼び出しは 1 問あたり n² 回。
template <class M, bool FAST> [[gnu::noinline]] void row(typename M::T* __restrict di, const typename M::T* __restrict dk, typename M::T dik, int n) {
 if constexpr(FAST && has_fast<M>) {
  for(int j= 0; j < n; ++j) di[j]= M::add(di[j], M::fast_mul(dik, dk[j]));
 } else {
  for(int j= 0; j < n; ++j) di[j]= M::add(di[j], M::mul(dik, dk[j]));
 }
}
// 2 行分 a[i][*] と a[i2][*] を、a[k][*] の読みを 1 回にして ⊕= する。行が 2 本なので、a[k][*] の読みが
// 1 要素あたり 1 回で済む (1 行ずつの道は 2 行で 2 回)。3 つの行は重ならない (i、i2、k は別) ので restrict を付ける。
template <class M, bool FAST> [[gnu::noinline]] void row2(typename M::T* __restrict di, typename M::T* __restrict di2, const typename M::T* __restrict dk, typename M::T dik, typename M::T di2k, int n) {
 if constexpr(FAST && has_fast<M>) {
  for(int j= 0; j < n; ++j) {
   const typename M::T b= dk[j];
   di[j]= M::add(di[j], M::fast_mul(dik, b));
   di2[j]= M::add(di2[j], M::fast_mul(di2k, b));
  }
 } else {
  for(int j= 0; j < n; ++j) {
   const typename M::T b= dk[j];
   di[j]= M::add(di[j], M::mul(dik, b));
   di2[j]= M::add(di2[j], M::mul(di2k, b));
  }
 }
}
template <class M, bool FAST> void pairs_impl(int n, typename M::T* a, std::size_t stride) {
 using T= typename M::T;
 for(int k= 0; k < n; ++k) {
  T* dk= a + std::size_t(k) * stride;
  int i= 0;
  for(; i + 1 < n; i+= 2) {
   T* d1= a + std::size_t(i) * stride;
   if(i != k && i + 1 != k) row2<M, FAST>(d1, d1 + stride, dk, d1[k], d1[stride + k], n);
   else {
    T* d2= i == k ? d1 + stride : d1;
    row<M, FAST>(d2, dk, d2[k], n);
   }
  }
  if(i < n && i != k) {
   T* d1= a + std::size_t(i) * stride;
   row<M, FAST>(d1, dk, d1[k], n);
  }
 }
}
template <class M, bool FAST, bool DIAG> void single_impl(int n, typename M::T* a, std::size_t stride) {
 using T= typename M::T;
 for(int k= 0; k < n; ++k) {
  T* dk= a + std::size_t(k) * stride;
  for(int i= 0; i < n; ++i) {
   if(i == k) continue;
   T* di= a + std::size_t(i) * stride;
   row<M, FAST>(di, dk, di[k], n);
  }
  // DIAG: 行 k 自身にも k を掛ける (a[k][*] ⊕= a[k][k] ⊗ a[k][*])。条件 2 では no-op だが、閉路を回ると 1 より良い頂点は
  // 対角が回すたびに良くなり、a[k][k] の star が 1 でなくなるかで閉路を見分けられる。dk は書き込みと読み込みが同じなので
  // __restrict を付けずに回す。
  if constexpr(DIAG) {
   const T dkk= dk[k];
   for(int j= 0; j < n; ++j) dk[j]= M::add(dk[j], M::mul(dkk, dk[j]));
  }
 }
}
// 対角へ 1 を足してから、値の範囲で道を選んで Floyd–Warshall を 1 行ずつ回す。DIAG は行 k 自身にも k を掛けるか。
template <class M, bool DIAG> void run_single(int n, typename M::T* a, std::size_t stride) {
 for(int i= 0; i < n; ++i) a[std::size_t(i) * stride + i]= M::add(a[std::size_t(i) * stride + i], M::one());
 if(all_one_sided<M>(a, n, stride)) single_impl<M, true, DIAG>(n, a, stride);
 else single_impl<M, false, DIAG>(n, a, stride);
}
// 同じく 2 行ずつ回す (条件 2 の道)。
template <class M> void run_pairs(int n, typename M::T* a, std::size_t stride) {
 for(int i= 0; i < n; ++i) a[std::size_t(i) * stride + i]= M::add(a[std::size_t(i) * stride + i], M::one());
 if(all_one_sided<M>(a, n, stride)) pairs_impl<M, true>(n, a, stride);
 else pairs_impl<M, false>(n, a, stride);
}
// bool の推移閉包 (到達)。行は 64 bit の語で、1 行 W = ⌈n / 64⌉ 語。n 列目より上の bit は 0 であること (最初に落とす)。
// 対角は必ず 1 にする (長さ 0 の歩道。閉包 A* の 1 にあたる)。k ごとに、k に届く行 i に行 k を OR する。O(n³ / 64)。
inline void reach(int n, u64* rows, int W) {
 if(int r= n & 63) {
  const u64 m= (u64(1) << r) - 1;
  for(int i= 0; i < n; ++i) rows[std::size_t(i) * W + W - 1]&= m;
 }
 for(int i= 0; i < n; ++i) rows[std::size_t(i) * W + (i >> 6)]|= u64(1) << (i & 63);
 for(int k= 0; k < n; ++k) {
  const u64* rk= rows + std::size_t(k) * W;
  const int qk= k >> 6;
  const u64 bk= u64(1) << (k & 63);
  for(int i= 0; i < n; ++i) {
   u64* ri= rows + std::size_t(i) * W;
   if(!(ri[qk] & bk)) continue;
   for(int q= 0; q < W; ++q) ri[q]|= rk[q];
  }
 }
}
}  // namespace closure_internal

// 条件 2 の半環の閉包 A* = I ⊕ A ⊕ A² ⊕ … を、n × n の正方行列 a (行優先、行の間隔 stride >= n) の上でその場で求める。
// 最初に対角へ 1 を足して (a[i][i] ⊕= 1)、A* が I を含むようにする。中身は Floyd–Warshall で、k ごとに
// a[i][j] ⊕= a[i][k] ⊗ a[k][j]。i = k の行は、条件 2 から (1 ⊕ a[k][k]) ⊗ a[k][j] = a[k][j] なので飛ばす。
// 2 行ずつ進めて a[k][*] の読みを 2 行で分け合う。入力の値は M の範囲にあること (MinPlus なら −INF 以上 INF 以下)。
// n × n の外 (j >= n や、stride > n の詰め物) は読み書きしない。
template <class M> void closure(int n, typename M::T* a, std::size_t stride) {
 static_assert(Semiring<M>, "M には半環 (using T、static T zero()、one()、add(T, T)、mul(T, T)) が要る");
 closure_internal::run_pairs<M>(n, a, stride);
}

// 条件 3 の閉包。M::star を持つ半環だけで使える。
//   1. 入力の「辺がある」(値が zero() でない) 関係から、到達の bit 行列を求める。
//   2. 条件 2 と同じ Floyd–Warshall を、行 k 自身にも k を掛けながら回す。閉路を回ると 1 より良くなる頂点は、対角の
//      star が 1 でなくなる (MinPlus なら負の閉路。対角の値は歩道の重みなので、真の閉包より小さくなることはない)。
//   3. i から届く発散した頂点 k から j に届く対 (i, j) を、k の star の値にする。印を通る歩道は閉路を何度でも回れるので、
//      その対の閉包は k の star の値になる。印の付かない対は、閉じた歩道を回らないので、2. の値がそのまま閉包になる。
// 印は足し算に使わない (印を付ける対を全部求めてから一括で置く) ので、印 + 値が印でなくなることはない。
// 入力に印 (MinPlus なら −INF) を含めないこと。
template <class M>
requires requires(typename M::T c) { M::star(c); }
void closure_with_cycle(int n, typename M::T* a, std::size_t stride) {
 static_assert(Semiring<M>, "M には半環 (using T、static T zero()、one()、add(T, T)、mul(T, T)) が要る");
 using T= typename M::T;
 const int W= (n + 63) >> 6;
 std::vector<closure_internal::u64> rows(std::size_t(n) * W, 0);
 for(int i= 0; i < n; ++i) {
  const T* ai= a + std::size_t(i) * stride;
  for(int j= 0; j < n; ++j)
   if(ai[j] != M::zero()) rows[std::size_t(i) * W + (j >> 6)]|= closure_internal::u64(1) << (j & 63);
 }
 closure_internal::reach(n, rows.data(), W);
 closure_internal::run_single<M, true>(n, a, stride);
 std::vector<closure_internal::u64> div(W, 0);
 std::vector<T> sv(n);
 bool any= false;
 for(int k= 0; k < n; ++k) {
  sv[k]= M::star(a[std::size_t(k) * stride + k]);
  if(sv[k] != M::one()) div[k >> 6]|= closure_internal::u64(1) << (k & 63), any= true;
 }
 if(!any) return;
 // i から届く発散した頂点 k から j に届く対を、k の star の値にする。
 for(int i= 0; i < n; ++i) {
  T* ai= a + std::size_t(i) * stride;
  for(int q= 0; q < W; ++q)
   for(closure_internal::u64 x= rows[std::size_t(i) * W + q] & div[q]; x; x&= x - 1) {
    const int k= q * 64 + std::countr_zero(x);
    const closure_internal::u64* rk= rows.data() + std::size_t(k) * W;
    for(int r= 0; r < W; ++r)
     for(closure_internal::u64 y= rk[r]; y; y&= y - 1) ai[r * 64 + std::countr_zero(y)]= sv[k];
   }
 }
}
