#pragma once
// 多変数の畳み込み (truncated)。dim で各次元の大きさを受け取り、n = ∏ dim 個の配列 2 本の、
// 各次元で dim_i 以上の次数を落とした積 (結果も n 個) を求める。
// 入力の形で 4 つの方式を選ぶ。
//   direct: 2 と 3 だけの、64 個未満の形。足し合わせる組を全部回る。
//   ranked: 2 と 3 だけで、2 が 3 個以上、Σ(dim_i - 1) < 24 の形。変数ごとに dim_i 個の点を入れ、係数の総次数を
//           t の冪で覚えて、点ごとに t の多項式を掛ける。NTT を使わず、AVX2 (SIMDe) のベクトル演算で回す。
//   split:  外の変数を学校式で回し、内の変数を grade ごとの変換で積む。見積もりが graded より小さいとき。
//   graded: 位置ごとの grade で重みづけした畳み込みを、grade の法の回数だけ足す。
// grade は chi[i] = Σ_j (i / (dim_0 ... dim_{j-1})) で、chi[i] + chi[j] と chi[i+j] の差は桁上がりの数になる。
// 重みを 1 の原始 m 乗根の冪にして m 通り足すと (m は変数の数以上)、桁上がりのある組だけが消えて、切り詰めた積が残る。
// 変換は単独の NTT の核 (dft / idft を持つ型。ntt.hpp の Ntt など) をテンプレート引数で受けて使う。
// このヘッダは核を読まず、核は使う側が include する。
// ranked は AVX2 の小道具 (ntt_avx2_tools.hpp) で回すので、先に ntt_scalar.hpp を読んだときは小道具を読まず、
// split か graded で回す (Codeforces の 64 KiB 用。同じ値になる)。
// K は法がコンパイル時に決まっている ZMod (ZMod<0> は使えない)。
// 方式の選び分けと計算量は md/base/core/convolve/multivariate.md にある。
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/core/util/simd.hpp"

// ranked は 8 レーンの小道具 (ntt_avx2_tools.hpp) で回す。x86 は AVX2、ほかは SIMDe で同じ道。
// スカラーの核を先に選んだときは、小道具を読まない。
#if defined(NEO_SIMD) && NEO_NTT_KERNEL != NEO_NTT_KERNEL_SCALAR
#define NEO_MULTIVARIATE_VEC 1
#include "neo/base/core/convolve/ntt_avx2_tools.hpp"
#endif

namespace multivariate_internal {
using u32= unsigned;
using u64= unsigned long long;
template <class T> using Buf= std::vector<T, alloc_internal::AllocNoInit<T>>;

// grade の法。変数の数 k 以上で最小の、P - 1 を割るもの。P - 1 は 2^20 で割れるので、大きさ 2 以上の変数しかなければ必ず見つかる。
template <unsigned P> constexpr int grade_modulus(std::size_t k) {
 for (u32 m: {1u, 2u, 4u, 7u, 8u, 14u, 16u, 17u, 28u, 32u})
  if (m >= k && (P - 1) % m == 0) return int(m);
 return 0;
}

// chi[i] = Σ_j floor(i / (n_0 ... n_{j-1}))。i を 1 進めるごとに、末尾の桁上がりの数だけ増える。
template <class T> void chi_table(const std::vector<int>& n, T* chi) {
 std::size_t size= 1;
 for (int d: n) size*= std::size_t(d);
 std::vector<int> digit(n.size(), 0);
 T c= 0;
 for (std::size_t i= 0; i < size; ++i) {
  chi[i]= c;
  for (std::size_t j= 0; j + 1 < n.size() && ++digit[j] == n[j]; ++j) digit[j]= 0, ++c;
 }
}

// graded の費用の見積もり (写しの定数)。
template <unsigned P> double graded_cost(const std::vector<int>& ns, std::size_t size) {
 const int m= grade_modulus<P>(ns.size());
 const int lg= std::max(6, int(std::bit_width(2 * size - 2)));
 return m * 0.25 * double(std::size_t(1) << lg) * lg;
}

struct SplitPlan {
 std::vector<char> outer;
 double cost= 1e300;
};

inline int split_log(std::size_t inner) { return std::max(7, int(std::bit_width(2 * inner - 1))); }

// 写しの plan_split と同じ探索。外の変数は大きい方から取る (内の位置の連続を長く保つ)。
// 変換の行を q 本そろえて持つので、メモリの上限 q * 2^lg <= 2^22 を足す。
template <unsigned P> SplitPlan plan_split(const std::vector<int>& ns, std::size_t size) {
 constexpr double kTransformCost= 0.107, kPassCost= 1.0;
 constexpr double kPairCost[6]= {0, 0.19, 0.13, 0.094, 0.094, 0.094};
 constexpr int kMaxSplitLog= 15;
 constexpr u32 kMaxBlock= 5;
 std::vector<u32> values(ns.begin(), ns.end());
 std::ranges::sort(values);
 const auto [first, last]= std::ranges::unique(values);
 values.erase(first, last);
 if (!values.empty() && values.front() == 1) values.erase(values.begin());
 std::vector<int> available, chosen(values.size(), 0), best_chosen;
 for (u32 v: values) available.push_back(int(std::ranges::count(ns, int(v))));
 double best= 1e300;
 const auto search= [&](auto&& self, std::size_t index, std::size_t q, std::size_t pairs, int count, std::size_t block) -> void {
  if (index == values.size()) {
   const int lg= split_log(size / q);
   if (q == 1 || q == size || q > 4096 || lg > kMaxSplitLog) return;  // 外だけ (内が 1 点) は split にしない
   if (std::size_t(q) << lg > (std::size_t(1) << 22)) return;  // 作業の配列 (q 本の行) の上限
   const int m= grade_modulus<P>(ns.size() - std::size_t(count));
   const double len= double(std::size_t(1) << lg);
   const double cost= m * (3.0 * double(q) * len * lg * kTransformCost + double(pairs) * len * kPairCost[block] + double(size) * kPassCost);
   if (cost < best) best= cost, best_chosen= chosen;
   return;
  }
  const std::size_t v= values[index];
  for (int c= 0; c <= available[index] && q <= 4096; ++c) {
   chosen[index]= c;
   self(self, index + 1, q, pairs, count + c, c > 0 && v <= kMaxBlock ? v : block);
   q*= v, pairs*= v * (v + 1) / 2;
  }
  chosen[index]= 0;
 };
 search(search, 0, 1, 1, 0, 1);
 SplitPlan plan;
 plan.outer.assign(ns.size(), false);
 if (best_chosen.empty()) return plan;
 for (std::size_t i= 0; i < values.size(); ++i)
  for (std::size_t l= ns.size(), left= std::size_t(best_chosen[i]); l-- > 0 && left;)
   if (u32(ns[l]) == values[i]) plan.outer[l]= true, --left;
 plan.cost= best;
 return plan;
}

// ranked を使える形か: 2 と 3 だけで、2 が 3 個以上、Σ(dim - 1) < 24。変数を 3 つに分けるので、64 個以上のとき。
inline bool ranked_fits(const std::vector<int>& dim) {
 int rank= 0, twos= 0, size= 1;
 for (int d: dim) {
  if (d != 2 && d != 3) return false;
  rank+= d - 1, twos+= d == 2;
  if (rank >= 24) return false;
  size*= d;
 }
 return twos >= 3 && size >= 64;
}

// 足し合わせる組を全部回る。2 と 3 だけの小さい形で使う。
template <class K> void direct(const int* dim, int l, int s, const K* f, const K* g, K* h) {
 const int d= dim[--l];
 s/= d;
 for (int a= 0; a < d; ++a)
  for (int b= 0; a + b < d; ++b)
   if (l) direct(dim, l, s, f + a * s, g + b * s, h + (a + b) * s);
   else h[a + b]+= f[a] * g[b];
}

// split と graded が使う、行の計算。値は 2P 未満。8 レーンの小道具があるときは、それで回す。
template <unsigned P> struct Rows {
 using Z= ZMod<P>;
 static constexpr int BLOCK= 32;  // dot がまとめて求める個数
 static constexpr u64 r= (u64(1) << 32) % P;
 // 積 (P^2 未満) の和は、2^32 で割った商が 4P 未満に収まる所まで足せる。そこで上の桁に r を掛けて畳むと、2^32 (r + 1) 未満に戻る。畳むまでに足せる積の数。
 static constexpr int FOLD= int(((u64(4 * P) << 32) - ((r + 1) << 32)) / (u64(P - 1) * (P - 1)));
#if defined(NEO_MULTIVARIATE_VEC)
 static constexpr unsigned dot_factor= unsigned(r);                    // dot の結果に掛けると、積の和になる
 static Z weight(Z w) { return w * Z(r); }                             // mul に渡す重みの表現
 static u32* words(Z* a) { return reinterpret_cast<u32*>(a); }
 static const u32* words(const Z* a) { return reinterpret_cast<const u32*>(a); }
 // dst = a w (add なら dst += a w)。
 template <bool add> static void mul(Z* dst, const Z* a, const Z* w, int n) {
  using namespace neo_ntt_avx2_internal;
  using neo_ntt_avx2_internal::V;
  int i= 0;
  for (; i + 8 <= n; i+= 8) {
   V x= vmul<P>(vload<P>(words(a + i)), vload<P>(words(w + i)));
   if constexpr (add) x= vlow<P>(vplus<P>(x, vload<P>(words(dst + i))));
   vstore<P>(words(dst + i), x);
  }
  for (; i < n; ++i) {
   const Z x= Z::raw(smul<P>(a[i].val(), w[i].val()));
   dst[i]= add ? dst[i] + x : x;
  }
 }
 static void canon(Z* a) {
  using namespace neo_ntt_avx2_internal;
  for (int i= 0; i < BLOCK; i+= 8) vstore<P>(words(a + i), vcanon<P>(vload<P>(words(a + i))));
 }
 // 積の和 (64 bit) の上の桁に r を掛けて畳む。
 [[gnu::always_inline]] static __m256i fold(__m256i z) {
  using namespace neo_ntt_avx2_internal;
  return _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(z, 32), vsplat<P>(mc<P>::r)), _mm256_blend_epi32(z, _mm256_setzero_si256(), 0xAA));
 }
 // 偶数と奇数のレーンの和 e と o を 2^32 で割り、2P 未満にして 1 本に戻す。和は 2^34 P 近くまであるので、P の倍数を足す還元では溢れる。2^32 で割った商どうしの差で求める。
 [[gnu::always_inline]] static __m256i reduce(__m256i e, __m256i o) {
  using namespace neo_ntt_avx2_internal;
  using neo_ntt_avx2_internal::V;
  const V pv= vsplat<P>(P), inv= vsplat<P>(0u - mc<P>::ni);
  const V p= _mm256_mul_epu32(_mm256_mul_epu32(e, inv), pv), q= _mm256_mul_epu32(_mm256_mul_epu32(o, inv), pv);
  const V t= _mm256_sub_epi32(vlow<P>(_mm256_blend_epi32(_mm256_srli_epi64(e, 32), o, 0xAA)), _mm256_blend_epi32(_mm256_srli_epi64(p, 32), q, 0xAA));
  return _mm256_min_epu32(t, _mm256_add_epi32(t, pv));
 }
 // h[t] = Σ_i f[x[i] + t] g[y[i] + t] / dot_factor (t < BLOCK)。f と g の値は P 未満。
 // 積は 64 bit のまま足し、還元は最後の 1 回だけにする。組ごとに還元する形より、掛け算が 3 分の 1 になる。
 static void dot(Z* h, const Z* f, const Z* g, const u32* x, const u32* y, int count) {
  using namespace neo_ntt_avx2_internal;
  using neo_ntt_avx2_internal::V;
  const V zero= _mm256_setzero_si256();
  const auto step= [&](V& e, V& o, const u32* a, const u32* b) __attribute__((always_inline)) {
   const V u= vload<P>(a), v= vload<P>(b);
   e= _mm256_add_epi64(e, _mm256_mul_epu32(u, v)), o= _mm256_add_epi64(o, _mm256_mul_epu32(_mm256_srli_epi64(u, 32), _mm256_srli_epi64(v, 32)));
   keep_order(e), keep_order(o);
  };
  for (int t= 0; t < BLOCK; t+= 16) {
   const u32 *a= words(f + t), *b= words(g + t);
   V e0= zero, o0= zero, e1= zero, o1= zero;
   for (int i= 0; i < count;) {
    for (const int end= std::min(count, i + FOLD); i < end; ++i) step(e0, o0, a + x[i], b + y[i]), step(e1, o1, a + x[i] + 8, b + y[i] + 8);
    if (i < count) e0= fold(e0), o0= fold(o0), e1= fold(e1), o1= fold(o1);
   }
   vstore<P>(words(h + t), reduce(e0, o0)), vstore<P>(words(h + t + 8), reduce(e1, o1));
  }
 }
#else
 static constexpr unsigned dot_factor= 1;
 static Z weight(Z w) { return w; }
 template <bool add> static void mul(Z* dst, const Z* a, const Z* w, int n) {
  for (int i= 0; i < n; ++i) dst[i]= add ? dst[i] + a[i] * w[i] : a[i] * w[i];
 }
 static void canon(Z* a) {
  for (int i= 0; i < BLOCK; ++i) a[i]= Z::raw(a[i].val());
 }
 static void dot(Z* h, const Z* f, const Z* g, const u32* x, const u32* y, int count) {
  u64 z[BLOCK]= {};
  for (int i= 0; i < count; ++i) {
   const Z *a= f + x[i], *b= g + y[i];
   if (i && i % FOLD == 0)
    for (u64& v : z) v= (v >> 32) * r + u32(v);
   for (int t= 0; t < BLOCK; ++t) z[t]+= u64(a[t].val()) * b[t].val();
  }
  for (int t= 0; t < BLOCK; ++t) h[t]= Z(z[t]);
 }
#endif
};
// grade の重み。位置 i の重みは w^{s chi(i)} で、戻すときは w^{-s chi(i)} scale / m を掛ける (w は 1 の原始 m 乗根、m は grade の法)。
template <unsigned P> struct Grades {
 using Z= ZMod<P>;
 int m;
 std::vector<u32> chi;
 std::vector<Z> weight, inverse;
 Grades(const std::vector<int>& dim, int n): m(grade_modulus<P>(dim.size())), chi(n), weight(n), inverse(n) {
  assert(m > 0), chi_table<u32>(dim, chi.data());
  for (u32& c : chi) c%= unsigned(m);
 }
 void set(int s, Z scale) {
  const Z up= ntt_internal::pow_mod(ntt_internal::primitive_root<P>(), u64(P - 1) / unsigned(m) * unsigned(s)), down= up.inv();
  Z a= Rows<P>::weight(Z(1)), b= Rows<P>::weight(scale / Z(m)), up_to[32], down_to[32];
  for (int r= 0; r < m; ++r, a*= up, b*= down) up_to[r]= Z::raw(a.val()), down_to[r]= Z::raw(b.val());
  for (std::size_t i= 0; i < chi.size(); ++i) weight[i]= up_to[chi[i]], inverse[i]= down_to[chi[i]];
 }
};

// ---------------------------------------------------------------------------------------------
// graded: grade s ごとに f と g を w^{s chi} で重みづけし、1 回の畳み込み (葉で積をまとめる
// Ntt::convolve_range) の先頭 n 項を w^{-s chi} / m で足す。写しの graded と同じ組み立て。
// chi の差は桁上がりの数だけずれるので、m >= k 回の和で、溢れた組は消える。
template <class Ntt, class K> std::vector<K> graded(const std::vector<int>& dim, const std::vector<K>& f, const std::vector<K>& g) {
 constexpr unsigned P= ntt_internal::static_ntt_mod<K>::mod;
 using Row= Rows<P>;
 const int n= int(f.size());
 std::vector<K> c(n);
 if (dim.size() == 1) return Ntt::template convolve_range<K>(f.data(), n, g.data(), n, 0, n, c.data()), c;
 Grades<P> grade(dim, n);
 Buf<K> work(3 * std::size_t(n));
 K *a= work.data(), *b= a + n, *h= b + n;
 for (int s= 0; s < grade.m; ++s) {
  grade.set(s, K(1));
  if (s) Row::template mul<false>(a, f.data(), grade.weight.data(), n), Row::template mul<false>(b, g.data(), grade.weight.data(), n);
  Ntt::template convolve_range<K>(s ? a : f.data(), n, s ? b : g.data(), n, 0, n, h);
  Row::template mul<true>(c.data(), h, grade.inverse.data(), n);
 }
 return c;
}

// ---------------------------------------------------------------------------------------------
// split: 外の変数を学校式で回し、内の変数を grade ごとの変換で積む。
// 入力を [外の位置][内の位置] に並べ替えて行にする。外の桁は大きい方から。変換は Ntt::dft / idft (長さ 2^lg)。
// 外の位置の組 a + b = e (桁ごとに a <= e) の積の和は、行の BLOCK 個ずつで取る。どの行の同じ所もキャッシュに載ったまま回せる。
// 行の間隔は、長さより 1 ライン (64 byte) だけ広くする。長さは 2 の冪なので、そのまま並べると、どの行の同じ所もキャッシュの同じ組に集まり、追い出し合う。
template <class Ntt, class K>
std::vector<K> split_convolve(const std::vector<int>& dim, const std::vector<K>& f, const std::vector<K>& g, const std::vector<char>& outer) {
 constexpr unsigned P= ntt_internal::static_ntt_mod<K>::mod;
 using Row= Rows<P>;
 const int k= int(dim.size());
 std::vector<int> outer_sizes, inner_sizes, step(k);  // step は、その変数の位置が 1 進むときの、並べ替えた先での進み
 int q= 1, inner= 1;
 for (int l= 0; l < k; ++l)
  if (outer[l]) outer_sizes.push_back(dim[l]), step[l]= q, q*= dim[l];
  else inner_sizes.push_back(dim[l]), step[l]= inner, inner*= dim[l];
 const int size= q * inner, len= 1 << split_log(std::size_t(inner)), gap= len + 16;
 assert(1 < q && q < size && size == int(f.size()));
 std::vector<u32> place(size);  // place[s] は、入力の位置 s の、並べ替えた先の位置
 for (int l= 0; l < k; ++l)
  if (outer[l]) step[l]*= inner;
 {
  std::vector<int> digit(k, 0);
  int at= 0;
  for (int s= 0; s < size; ++s) {
   place[s]= u32(at);
   for (int l= 0; l < k; ++l) {
    at+= step[l];
    if (++digit[l] < dim[l]) break;
    digit[l]= 0, at-= step[l] * dim[l];
   }
  }
 }
 // e ごとの組 (a, e - a) を、変換の行の先頭の位置で持つ。
 std::vector<u32> x, y, start{0};
 {
  std::vector<int> digit(outer_sizes.size(), 0), sub(outer_sizes.size());
  for (int e= 0; e < q; ++e) {
   std::fill(sub.begin(), sub.end(), 0);
   for (std::size_t j= 0; j < sub.size();) {
    int a= 0;
    for (std::size_t t= sub.size(); t--;) a= a * outer_sizes[t] + sub[t];
    x.push_back(u32(a * gap)), y.push_back(u32((e - a) * gap));
    for (j= 0; j < sub.size() && sub[j] == digit[j]; ++j) sub[j]= 0;
    if (j < sub.size()) ++sub[j];
   }
   start.push_back(u32(x.size()));
   for (std::size_t j= 0; j < digit.size() && ++digit[j] == outer_sizes[j]; ++j) digit[j]= 0;
  }
 }
 Buf<K> in(2 * std::size_t(size)), sum(size), work(std::size_t(3 * q) * gap);
 std::vector<K> c(size);
 Grades<P> grade(inner_sizes, inner);
 for (int s= 0; s < size; ++s) in[place[s]]= f[s], in[size + place[s]]= g[s];
 K *fs= work.data(), *gs= fs + std::size_t(q) * gap, *hs= gs + std::size_t(q) * gap;
 for (int s= 0; s < grade.m; ++s) {
  grade.set(s, K(Row::dot_factor));
  for (int a= 0; a < 2 * q; ++a) {
   K* row= fs + std::size_t(a) * gap;
   Row::template mul<false>(row, in.data() + std::size_t(a) * inner, grade.weight.data(), inner);
   std::fill(row + inner, row + len, K()), Ntt::template dft<P>(row, len);
  }
  for (int t= 0; t < len; t+= Row::BLOCK) {
   for (int a= 0; a < 2 * q; ++a) Row::canon(fs + std::size_t(a) * gap + t);
   for (int e= 0; e < q; ++e) Row::dot(hs + std::size_t(e) * gap + t, fs + t, gs + t, x.data() + start[e], y.data() + start[e], int(start[e + 1] - start[e]));
  }
  for (int e= 0; e < q; ++e) {
   K *row= hs + std::size_t(e) * gap, *to= sum.data() + std::size_t(e) * inner;
   Ntt::template idft<P>(row, len);
   if (s) Row::template mul<true>(to, row, grade.inverse.data(), inner);
   else Row::template mul<false>(to, row, grade.inverse.data(), inner);
  }
 }
 for (int s= 0; s < size; ++s) c[s]= sum[place[s]];
 return c;
}

// ---------------------------------------------------------------------------------------------
#if defined(NEO_MULTIVARIATE_VEC)
// ranked: 大きさが 2 と 3 の変数だけの形。変数ごとに点 (2 なら 0 と 1、3 なら 0 と 1 と -1) を入れ、消えた次数は t の冪で覚えておく。点ごとに t の多項式を掛け、補間したあとで、次数の合う係数だけを取る。
// 桁の列 i の係数は、t の次数を桁の和 |i| だけ引いて持つ。こうすると、どの段でも t の次数は 0 から始まり、評価で足し合わせるのは両方にある次数だけになる。
// 変数は、上から次の 3 つに分ける。
//   外：1 つずつ点を入れて降りる。t^r の係数の並び (行) を先頭の番地で持ち、足す相手のない行は写さずにもとの行を指す。
//   レーン：全部の点 (32 個、24 個、8 個のどれか) を、次数の上限の順に並べ、8 点ずつを AVX2 の 8 レーンに置く。同じベクトルの中で次数の幅が揃うので、掛け算の無駄が減る。
//   内：残り。レーンと合わせて L1 に収まる大きさなので、変数ごとに全体を回す。
template <unsigned P> class Ranked {
 using V= __m256i;
 using Z= ZMod<P>;
 using Row= const u32*;
 static constexpr int RANKS= 28;  // t の次数は 23 まで。残りは、掛け算が 0 を置いたり、余分に書いたりする場所
 // 桁の列か点の、桁の和、次数の上限、0 でない変数の数。
 struct Point {
  int sum= 0, cap= 0, nz= 0;
 };
 // 1 つの変数の評価と補間。row は桁ごとの場所。low は下の変数の桁の和、cap と nz は上の変数の点のもの、high は上の変数の次数の和。
 struct Step {
  int size, row[4], low, cap, nz, high;
 };
 // レーンの変数か、内の変数の組。大きさ 4 は、大きさ 2 の変数 2 つをまとめたもの。
 struct Block {
  std::vector<int> size, row;  // 変数の大きさ、位置ごとの、作業場での行の番号
  std::vector<Point> points{Point()};
  std::vector<Step> steps;  // 上の変数から
  int high= 0;
  static Point digit(int n, int d) {
   const int bits= (d & 1) + (d >> 1);
   return n == 4 ? Point{bits, bits, bits} : Point{d, d ? n - 1 : 0, d > 0};
  }
  void add(int n) {
   const std::size_t total= points.size();
   for (std::size_t i= total; i < n * total; ++i) {
    const Point p= points[i % total], q= digit(n, int(i / total));
    points.push_back({p.sum + q.sum, p.cap + q.cap, p.nz + q.nz});
   }
   size.push_back(n), high+= digit(n, n - 1).cap;
  }
  // 大きさ 2 の変数 twos 個と、大きさ 3 の変数 threes 個。
  explicit Block(int twos= 0, int threes= 0) {
   if (twos % 2) add(2);
   for (int i= 0; i < twos / 2; ++i) add(4);
   for (int i= 0; i < threes; ++i) add(3);
   row.resize(points.size());
  }
  void connect() {
   for (int v= int(size.size()), gap= int(points.size()), upper= 0; v--;) {
    gap/= size[v];
    for (int at= 0; at < int(points.size()); ++at) {
     if (at / gap % size[v]) continue;
     const Point &below= points[at % gap], &above= points[at - at % gap];
     Step s{size[v], {}, below.sum, above.cap, above.nz, upper};
     for (int d= 0; d < size[v]; ++d) s.row[d]= row[at + d * gap] * RANKS;
     steps.push_back(s);
    }
    upper+= digit(size[v], size[v] - 1).cap;
   }
  }
 };
 Block in, lane;
 std::vector<int> size, length{1}, place, offset;  // 並べ替えたあとの変数の大きさ、それより下の大きさの積、入力での間隔。内の位置の、入力での番地
 int k, threes, inner, bottom, m, count, groups;   // 変数の数、大きさ 3 の数、内の数、内とレーンの数。内の位置の数、レーンの点の数、内の位置を 8 個ずつにした組の数
 bool sorted= true;                                // 並べ替えが要らないか
 Point group[4];                                   // 8 点の組ごとの、次数の上限の最大と、0 でない変数の数の最小
 Buf<u32> blocks;                                    // finish の作業場

 static V plus(V a, V b, V mod) {
  const V t= _mm256_add_epi32(a, b);
  return _mm256_min_epu32(t, _mm256_sub_epi32(t, mod));
 }
 static V minus(V a, V b, V mod) {
  const V t= _mm256_sub_epi32(a, b);
  return _mm256_min_epu32(t, _mm256_add_epi32(t, mod));
 }
 // 値は変えずに、GCC に中身を分からなくする。0 に使うと、数個の 0 を書くのに memset を呼ばなくなる。番地に使うと、隣の繰り返しで読んだ値をレジスタに残そうとしなくなる (残すとレジスタが足りず、メモリに溢れる)。
 template <class T> [[gnu::always_inline]] static void opaque([[maybe_unused]] T& x) {
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
  if constexpr (std::is_pointer_v<T>) asm("" : "+r"(x));
  else asm("" : "+x"(x));
#endif
 }
 static V get(Row p) { return neo_ntt_avx2_internal::vload<P>(p); }
 static void put(u32* p, V x) { neo_ntt_avx2_internal::vstore<P>(p, x); }

 static void forward(V* x, const Block& block, int cap) {
  const V mod= _mm256_set1_epi32(int(P)), zero= _mm256_setzero_si256();
  for (const Step& s: block.steps) {
   V *a= x + s.row[0], *b= x + s.row[1], *c= x + s.row[2], *d= x + s.row[3];
   const int end= s.low + cap + s.cap;
   if (s.size == 2) {
    for (int r= s.low; r <= end; ++r) b[r]= plus(a[r], b[r], mod);
    continue;
   }
   a[end + 1]= a[end + 2]= b[end + 2]= zero;
   if (s.size == 3)
    for (int r= s.low; r <= end + 2; ++r) {
     const V even= plus(a[r], c[r], mod), odd= b[r];
     b[r]= plus(even, odd, mod), c[r]= minus(even, odd, mod);
    }
   else {
    c[end + 2]= zero;
    for (int r= s.low; r <= end + 2; ++r) {
     const V p= a[r], q= c[r], u= plus(p, b[r], mod), v= plus(q, d[r], mod);
     b[r]= u, c[r]= plus(p, q, mod), d[r]= plus(u, v, mod);
    }
   }
  }
 }
 static void backward(V* x, const Block& block, int nz, int rest) {
  const V mod= _mm256_set1_epi32(int(2 * P));
  for (std::size_t i= block.steps.size(); i--;) {
   const Step& s= block.steps[i];
   V *a= x + s.row[0], *b= x + s.row[1], *c= x + s.row[2], *d= x + s.row[3];
   const int from= nz + s.low + s.nz, end= rest + s.low + s.high;
   if (s.size == 2)
    for (int r= from + 1; r <= end + 1; ++r) b[r]= minus(b[r], a[r], mod);
   else if (s.size == 3)
    for (int r= from; r <= end + 2; ++r) {
     const V twice= plus(a[r], a[r], mod), p= b[r], q= c[r];
     a[r]= twice, b[r]= minus(p, q, mod), c[r]= minus(plus(p, q, mod), twice, mod);
    }
   else
    for (int r= from + 1; r <= end + 2; ++r) {
     const V p= a[r], u= minus(b[r], p, mod), q= c[r];
     b[r]= u, c[r]= minus(q, p, mod), d[r]= minus(minus(d[r], q, mod), u, mod);
    }
  }
 }
 // 内の位置の g 番目の 8 個の、最初の位置。m が 8 の倍数でないときは、最後の組を手前に重ねる。
 int first(int g) const { return std::min(8 * g, m - 8); }
 // x から 8 行の先頭と、それを内の位置 q, ..., q + 7 の桁の和だけずらした先頭。
 void rows(V* x, int q, V** base, V** shifted) const {
  for (int i= 0; i < 8; ++i) base[i]= x + i * RANKS, shifted[i]= base[i] + in.points[q + i].sum;
 }
 static void turn(V* const* from, V* const* to, int first, int last, int step) {
  for (int r= first; r != last; r+= step) {
   V t[8];
#pragma GCC unroll 8
   for (int i= 0; i < 8; ++i) t[i]= from[i][r];
   neo_ntt_avx2_internal::transpose8<P>(t);
#pragma GCC unroll 8
   for (int i= 0; i < 8; ++i) to[i][r]= t[i];
  }
 }
 // 行を読み、レーンの変数に点を入れて、8 点ずつのベクトルに並べ替える。x の行 g count + 8 u + i は、u 番目の 8 点の、内の位置 first(g) + i の多項式になる。
 void enter(const Row* row, int cap, V* x) const {
  V zero= _mm256_setzero_si256();
  opaque(zero);
  for (int g= 0; g < groups; ++g) {
   const int q= first(g);
   for (int e= 0; e < count; ++e) {
    V* const a= x + lane.row[e] * RANKS;
    const int low= lane.points[e].sum;
    for (int r= 0; r < low; ++r) a[r]= zero;
    for (int r= 0; r <= cap; ++r) a[low + r]= neo_ntt_avx2_internal::vcanon<P>(get(row[r] + e * m + q));
    for (int r= low + cap + 1; r <= cap + lane.high; ++r) a[r]= zero;
   }
   forward(x, lane, cap);
   for (int u= 0; u < count; u+= 8, x+= 8 * RANKS) {
    V *base[8], *shifted[8];
    rows(x, q, base, shifted), turn(base, shifted, cap + group[u / 8].cap, -1, -1);
    for (int i= 0; i < 8; ++i)
     for (V* a= base[i]; a < shifted[i]; ++a) *a= zero;
   }
  }
 }
 // enter の逆。c の行 nz, ..., rest に書く。重ねた所は、上の組が書いた値を下の組が上書きする。
 void leave(V* x, u32* const* row, int nz, int rest) const {
  for (int g= groups; g--;) {
   const int q= first(g);
   V* const y= x + g * count * RANKS;
   for (int u= 0; u < count; u+= 8) {
    V *base[8], *shifted[8];
    rows(y + u * RANKS, q, base, shifted), turn(shifted, base, nz + group[u / 8].nz, rest + lane.high + 1, 1);
   }
   backward(y, lane, nz, rest);
   for (int e= 0; e < count; ++e)
    for (int r= nz; r <= rest; ++r) put(row[r] + e * m + q, y[lane.row[e] * RANKS + lane.points[e].sum + r]);
  }
 }
 // x と y は次数が cap 以下の t の多項式。積の t^low, ..., t^top の係数 (2^-32 倍) を x に書く。
 // 上の係数から 4 つずつ求めるので、x のまだ使う所は上書きされない。y の前後の 3 つずつには 0 を置く。
 static void product(V* x, V* y, int cap, int low, int top) {
  using namespace neo_ntt_avx2_internal;
  V zero= _mm256_setzero_si256(), odd[RANKS + 8];
  opaque(zero);
#pragma GCC unroll 3
  for (int i= 0; i < 3; ++i) y[i - 3]= y[cap + 1 + i]= odd[i + 1]= odd[cap + 5 + i]= zero;
  for (int i= 0; i <= cap; ++i) odd[i + 4]= _mm256_srli_epi64(y[i], 32);
  const int end= std::min(top, 2 * cap);
  for (int r= low + (end - low) / 4 * 4; r >= low; r-= 4) {
   V s0= zero, s1= zero, s2= zero, s3= zero, t0= zero, t1= zero, t2= zero, t3= zero;
   for (int i= std::max(0, r - cap), stop= std::min(r + 3, cap) + 1; i < stop;) {
    for (const int part= std::min(stop, i + Rows<P>::FOLD); i < part; ++i) {
     const V a= x[i], b= _mm256_srli_epi64(a, 32), *p= y + r - i, *q= odd + 4 + r - i;
     opaque(p), opaque(q);
     s0= _mm256_add_epi64(s0, _mm256_mul_epu32(a, p[0])), s1= _mm256_add_epi64(s1, _mm256_mul_epu32(a, p[1]));
     s2= _mm256_add_epi64(s2, _mm256_mul_epu32(a, p[2])), s3= _mm256_add_epi64(s3, _mm256_mul_epu32(a, p[3]));
     t0= _mm256_add_epi64(t0, _mm256_mul_epu32(b, q[0])), t1= _mm256_add_epi64(t1, _mm256_mul_epu32(b, q[1]));
     t2= _mm256_add_epi64(t2, _mm256_mul_epu32(b, q[2])), t3= _mm256_add_epi64(t3, _mm256_mul_epu32(b, q[3]));
    }
    if (i < stop)
     for (V* s: {&s0, &s1, &s2, &s3, &t0, &t1, &t2, &t3}) *s= Rows<P>::fold(*s);
   }
   x[r]= Rows<P>::reduce(s0, t0), x[r + 1]= Rows<P>::reduce(s1, t1), x[r + 2]= Rows<P>::reduce(s2, t2), x[r + 3]= Rows<P>::reduce(s3, t3);
  }
  for (int r= end + 1; r <= top; ++r) x[r]= zero;
 }
 // 残りがレーンと内の変数だけになった所。
 void finish(const Row* f, const Row* g, int cap, u32* const* c, int nz, int rest) {
  V *const x= reinterpret_cast<V*>(blocks.data()) + 4, *const y= x + (groups * count + 1) * RANKS;  // product は y の前の 3 個にも書く
  enter(f, cap, x), enter(g, cap, y);
  for (int u= 0; u < count; u+= 8) {
   V *a= x + u * RANKS, *b= y + u * RANKS;
   const int up= cap + group[u / 8].cap, low= nz + group[u / 8].nz;
   forward(a, in, up), forward(b, in, up);
   for (int q= 0; q < m; ++q) product(a + in.row[q] * RANKS, b + in.row[q] * RANKS, up + in.points[q].cap, low + in.points[q].nz, rest + lane.high + in.high);
   backward(a, in, low, rest + lane.high);
  }
  leave(x, c, nz, rest);
 }
 // 行 f (次数 cap 以下) の、いちばん上の変数 (大きさ n) に点 1 と -1 を入れた行を a に作る。1 行は s 個。
 static void evaluate(int n, int s, const Row* f, int cap, Row (*a)[RANKS], u32*& work) {
  const V mod= _mm256_set1_epi32(int(2 * P));
  for (int r= 0; r < cap + n; ++r) {
   Row x= r <= cap ? f[r] : nullptr, odd= r > 0 && r <= cap + 1 ? f[r - 1] + s : nullptr, y= n == 3 && r > 1 ? f[r - 2] + 2 * s : nullptr;
   if (!x) std::swap(x, y);
   if (!odd || (n == 2 && !x)) {
    a[1][r]= a[2][r]= x ? x : odd;
    continue;
   }
   u32 *p= work, *q= p + s;
   if (!x) x= p, std::fill_n(p, s, 0u);
   a[1][r]= p, a[2][r]= q, work+= (n - 1) * s;
   if (n == 2)
#pragma GCC unroll 4
    for (int i= 0; i < s; i+= 8) put(p + i, plus(get(x + i), get(odd + i), mod));
   else
#pragma GCC unroll 2
    for (int i= 0; i < s; i+= 8) {
     const V u= y ? plus(get(x + i), get(y + i), mod) : get(x + i), v= get(odd + i);
     put(p + i, plus(u, v, mod)), put(q + i, minus(u, v, mod));
    }
  }
 }
 // f と g の行 r (0 <= r <= cap) は t^r の係数。答えの行 r (nz <= r <= rest) を c に書く。残りの変数は 0, ..., l - 1。
 void solve(int l, const Row* f, const Row* g, int cap, u32* const* c, int nz, int rest, u32* work) {
  if (l == bottom) return finish(f, g, cap, c, nz, rest);
  const V mod= _mm256_set1_epi32(int(2 * P));
  const int n= size[--l], s= length[l], up= rest + n - 1;
  u32* h[3][RANKS]= {};  // 点 p の答えの行。r 行目は、c の桁 p の r - p 行目に置く。そこに無い行だけ別に取る
  for (int p= 0; p < n; ++p)
   for (int r= nz + (p > 0); r <= up; ++r)
    if (r - p >= nz && r - p <= rest) h[p][r]= c[r - p] + p * s;
    else h[p][r]= work, work+= s;
  solve(l, f, g, cap, h[0], nz, up, work);
  Row a[3][RANKS], b[3][RANKS];
  evaluate(n, s, f, cap, a, work), evaluate(n, s, g, cap, b, work);
  for (int p= 1; p < n; ++p) solve(l, a[p], b[p], cap + n - 1, h[p], nz + 1, up, work);
  for (int r= nz; r <= up; ++r) {
   u32 *x= h[0][r], *p= r > nz ? h[1][r] : nullptr, *q= r > nz && n == 3 ? h[2][r] : nullptr;
   if (q)
#pragma GCC unroll 2
    for (int i= 0; i < s; i+= 8) {
     const V twice= plus(get(x + i), get(x + i), mod), u= get(p + i), v= get(q + i);
     put(x + i, twice), put(p + i, minus(u, v, mod)), put(q + i, minus(plus(u, v, mod), twice, mod));
    }
   else if (n == 3)
    for (int i= 0; i < s; i+= 8) put(x + i, plus(get(x + i), get(x + i), mod));
   else if (p)
#pragma GCC unroll 4
    for (int i= 0; i < s; i+= 8) put(p + i, minus(get(p + i), get(x + i), mod));
  }
 }
 // 入力の並びの番地 x と、並べ替えたあとの番地 y を、内の変数の分ずつ copy(x, y) に渡す。
 template <class F> void walk(int l, int x, int y, const F& copy) const {
  if (l == inner) return copy(x, y);
  --l;
  for (int d= 0; d < size[l]; ++d) walk(l, x + d * place[l], y + d * length[l], copy);
 }
public:
 explicit Ranked(const std::vector<int>& dim): k(int(dim.size())) {
  std::vector<int> stride{1}, order, vars[2];  // vars は、大きさ 2 の変数と大きさ 3 の変数
  for (int l= 0; l < k; ++l) vars[dim[l] - 2].push_back(l), stride.push_back(stride[l] * dim[l]);
  const int twos= int(vars[0].size());
  threes= k - twos;
  // レーンは、2 が 8 個以上あれば 2 を 5 個、なければ 2 を 3 個と、余っていれば 3 を 1 個。内は 2 を 3 個で、足りなければ大きさが 8 以上になるまで 3 を足す。
  const int wide= twos >= 8 ? 5 : 3, low= std::min(twos - wide, 3);
  int used= 0;
  for (int t= 1 << low; t < 8; t*= 3) ++used;
  const int extra= wide == 3 && used < threes;
  const auto take= [&](int kind, int from, int to) { order.insert(order.end(), vars[kind].begin() + from, vars[kind].begin() + to); };
  take(0, 0, low), take(1, 0, used), take(0, low, low + wide), take(1, used, threes), take(0, low + wide, twos);
  for (int l: order) sorted= sorted && stride[l] == length.back(), size.push_back(dim[l]), place.push_back(stride[l]), length.push_back(length.back() * dim[l]);
  in= Block(low, used), lane= Block(wide, extra);
  inner= low + used, bottom= inner + wide + extra, m= length[inner], count= int(lane.points.size()), groups= (m + 7) / 8;
  offset= {0};
  for (int l= 0; l < inner; ++l)
   for (int i= 0; i < length[l + 1] - length[l]; ++i) offset.push_back(offset[i] + place[l]);
  for (int q= 0; q < m; ++q) in.row[q]= q / 8 * count + q - first(q / 8);
  // レーンの点は、次数の上限の順に置く。
  int next[RANKS]= {};
  for (const Point& p: lane.points) ++next[p.cap + 1];
  for (int i= 1; i < RANKS; ++i) next[i]+= next[i - 1];
  for (Point& g: group) g.nz= RANKS;
  for (int e= 0; e < count; ++e) {
   const Point& p= lane.points[e];
   Point& g= group[(lane.row[e]= next[p.cap]++) / 8];
   g.cap= std::max(g.cap, p.cap), g.nz= std::min(g.nz, p.nz);
  }
  in.connect(), lane.connect();
  blocks.resize(std::size_t(2 * groups * count + 2) * RANKS * 8);
 }
 std::vector<Z> multiply(const std::vector<Z>& f, const std::vector<Z>& g) {
  const std::size_t n= f.size();
  std::size_t need= sorted ? 0 : 3 * n;
  for (int l= k, cap= 0; l-- > bottom; cap+= size[l] - 1) need+= std::size_t(length[l]) * (size[l] == 2 ? 1 + 2 * cap : 8 + 4 * cap);
  std::vector<Z> c(n);
  Buf<u32> buf(need);
  Row a= Rows<P>::words(f.data()), b= Rows<P>::words(g.data());
  u32 *work= buf.data(), *to= Rows<P>::words(c.data()), *h= to;
  if (!sorted) {
   u32 *x= work, *y= x + n;
   h= y + n, work= h + n;
   walk(k, 0, 0, [&](int i, int j) {
    for (int q= 0; q < m; ++q) x[j + q]= a[i + offset[q]], y[j + q]= b[i + offset[q]];
   });
   a= x, b= y;
  }
  solve(k, &a, &b, 0, &h, 0, 0, work);
  if (!sorted)
   walk(k, 0, 0, [&](int i, int j) {
    for (int q= 0; q < m; ++q) to[i + offset[q]]= h[j + q];
   });
  // 積には 2^-32 が、大きさ 3 の変数の補間には 2 が、1 つずつ付いている。
  using namespace neo_ntt_avx2_internal;
  const V scale= vsplat<P>(smont<P>(u32(u64(mc<P>::r) * spow<P>((P + 1) / 2, u64(threes)) % P)));
  for (std::size_t i= 0; i < n; i+= 8) put(to + i, vmul<P, true>(get(to + i), scale));
  return c;
 }
};
#endif  // NEO_MULTIVARIATE_VEC

}  // namespace multivariate_internal

template <class Ntt, class K> std::vector<K> multivariate_convolve(const std::vector<int>& dim, const std::vector<K>& f, const std::vector<K>& g) {
 static_assert(ntt_internal::static_ntt_mod<K>::value, "多変数の畳み込みは、法がコンパイル時に決まった ntt_friendly な ZMod だけ");
 constexpr unsigned P= ntt_internal::static_ntt_mod<K>::mod;
 std::size_t n= 1;
 std::vector<int> ns;  // 大きさ 1 の変数は、あってもなくても同じ
 for (int d: dim) {
  n*= std::size_t(d);
  if (d != 1) ns.push_back(d);
 }
 assert(f.size() == n && g.size() == n);
 if (n == 0) return {};
 if (ns.empty()) return {f[0] * g[0]};
 if (n < 64 && std::ranges::all_of(ns, [](int d) { return d <= 3; })) {
  std::vector<K> h(n);
  multivariate_internal::direct(ns.data(), int(ns.size()), int(n), f.data(), g.data(), h.data());
  return h;
 }
#if defined(NEO_MULTIVARIATE_VEC)
 if (multivariate_internal::ranked_fits(ns)) return multivariate_internal::Ranked<P>(ns).multiply(f, g);
#endif
 const auto plan= multivariate_internal::plan_split<P>(ns, n);
 if (plan.cost < multivariate_internal::graded_cost<P>(ns, n)) return multivariate_internal::split_convolve<Ntt, K>(ns, f, g, plan.outer);
 return multivariate_internal::graded<Ntt, K>(ns, f, g);
}
