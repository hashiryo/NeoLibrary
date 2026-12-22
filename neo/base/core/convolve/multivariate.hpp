#pragma once
// 多変数の畳み込み (truncated)。dim で各次元の大きさを受け取り、n = ∏ dim 個の配列 2 本の、
// 各次元で dim_i 以上の次数を落とした積 (結果も n 個) を求める。
// 入力の形で 3 つの方式を選ぶ。
//   ranked: 各次元が 2 か 3 で、2 が 3 個以上で、Σ(dim_i - 1) < 24 のとき。各変数を dim_i 点で評価し、
//           係数の総次数を rank の軸に持つ。NTT を使わず、AVX2 (SIMDe) のベクトル演算で回す。
//   split:  外の変数を学校式で回し、内の変数を grade ごとの変換で積む。見積もりが graded より小さいとき。
//   graded: chi のクラスごとに変換する形と、grade の法で重みづけして grade ごとに 1 回畳み込む形 (fused)。
//           fused を既定にする (arm の SIMDe ではクラス形より 1.47 倍遅いが、x86 と同じ道にする)。
// ランクの変数 chi[i] = Σ_j (i / (dim_0 ... dim_{j-1})) を使う。chi[i] + chi[j] ≡ chi[i+j] (mod k) で、
// 桁上がりは chi が k だけ進むことに吸収されるので、クラスごとに長さ 2n 以上の変換をして、
// (i, j) の組のクラス i + j (mod k) に足せば、truncated の積が戻る。
// 変換は単独の NTT の核 (dft / idft を持つ型。ntt.hpp の Ntt など) をテンプレート引数で受けて使う。
// このヘッダは核を読まず、核は使う側が include する。
// ranked は AVX2 の小道具 (ntt_avx2_tools.hpp) で回すので、先に ntt_scalar.hpp を読んだときは小道具を読まず、
// ranked の形も graded (クラス形) で回す (Codeforces の 64 KiB 用。NttScalar でも同じ値になる)。
// K は法がコンパイル時に決まっている ZMod (ZMod<0> は使えない)。
// 方式の選び分けと計算量は md/base/core/convolve/multivariate.md にある。
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/core/util/simd.hpp"

// ranked は 8 レーンの小道具 (ntt_avx2_tools.hpp) で回す。x86 は AVX2、ほかは SIMDe で同じ道。
// スカラーの核を先に選んだときは、小道具を読まない (ranked の形は graded のクラス形に回す)。
#if defined(NEO_SIMD) && NEO_NTT_KERNEL != NEO_NTT_KERNEL_SCALAR
#define NEO_MULTIVARIATE_VEC 1
#include "neo/base/core/convolve/ntt_avx2_tools.hpp"
#endif

// graded の既定は fused。arm (SIMDe) でも x86 と同じ道にする。
#if defined(NEO_SIMD)
#define NEO_MULTIVARIATE_FUSED 1
#endif

namespace multivariate_internal {
using u32= unsigned;
using u64= unsigned long long;

// grade の法 (変数の数以上で最小の、写し 409673 と同じ並びから選ぶ)。P-1 を割るものだけを使う。
// 見つからなければ 0 を返し、grade を使う方式は選ばない (その形はクラス形に回す)。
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

// graded の費用の見積もり (写しの定数)。grade の法が取れない形は 1e300 にして、split を選ばせない。
template <unsigned P> double graded_cost(const std::vector<int>& ns, std::size_t size) {
 const int m= grade_modulus<P>(ns.size());
 if (m == 0) return 1e300;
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
   if (m == 0) return;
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

// ranked を使える形か: 各次元が 2 か 3 で、2 が 3 個以上、Σ(dim - 1) < 24。
inline bool ranked_fits(const std::vector<int>& dim) {
 int rank= 0, twos= 0;
 bool small= true;
 for (int d: dim) rank+= d - 1, twos+= (d == 2), small= small && (d == 2 || d == 3);
 return small && twos >= 3 && rank < 24;
}

// ---------------------------------------------------------------------------------------------
// graded (class): chi のクラスごとに変換し、クラスどうしの点ごとの積を足す (写しを入れる前の形)。
template <class Ntt, class K> std::vector<K> graded_class(const std::vector<int>& dim, const std::vector<K>& f, const std::vector<K>& g) {
 constexpr unsigned P= ntt_internal::static_ntt_mod<K>::mod;
 const int k= int(dim.size());
 int n= 1;
 for (int d: dim) n*= d;
 if (k == 0) return {f[0] * g[0]};
 if (n == 0) return {};
 // chi[i] = Σ_j (i / (dim_0 ... dim_{j-1})) mod k
 std::vector<int> chi(n, 0);
 for (int i= n; i--;)
  for (int den= 1, j= 0; j < k; ++j) chi[i]+= i / (den*= dim[j]);
 for (int i= n; i--;) chi[i]%= k;
 int m= 1;
 while (m < 2 * n) m<<= 1;
 std::vector<K> a(size_t(k) * m), b(size_t(k) * m), c(size_t(k) * m, K());
 for (int i= 0; i < n; ++i) a[size_t(chi[i]) * m + i]= f[i], b[size_t(chi[i]) * m + i]= g[i];
 for (int t= 0; t < k; ++t) Ntt::template dft<P>(a.data() + size_t(t) * m, m);
 for (int t= 0; t < k; ++t) Ntt::template dft<P>(b.data() + size_t(t) * m, m);
 for (int i= 0; i < k; ++i)
  for (int j= 0; j < k; ++j) {
   int l= i + j;
   if (l >= k) l-= k;
   K* cl= c.data() + size_t(l) * m;
   const K* ai= a.data() + size_t(i) * m;
   const K* bj= b.data() + size_t(j) * m;
   for (int t= 0; t < m; ++t) cl[t]+= ai[t] * bj[t];
  }
 for (int t= 0; t < k; ++t) Ntt::template idft<P>(c.data() + size_t(t) * m, m);
 std::vector<K> r(n);
 for (int i= 0; i < n; ++i) r[i]= c[size_t(chi[i]) * m + i];
 return r;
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
 // h[t] = Σ_i f[x[i] + t] g[y[i] + t] / dot_factor (t < BLOCK)。f と g の値は P 未満。
 // 積は 64 bit のまま足し、還元は最後の 1 回だけにする。組ごとに還元する形より、掛け算が 3 分の 1 になる。
 static void dot(Z* h, const Z* f, const Z* g, const u32* x, const u32* y, int count) {
  using namespace neo_ntt_avx2_internal;
  const V zero= _mm256_setzero_si256(), pv= vsplat<P>(P), inv= vsplat<P>(0u - mc<P>::ni), rv= vsplat<P>(mc<P>::r);
  const auto step= [&](V& e, V& o, const u32* a, const u32* b) __attribute__((always_inline)) {
   const V u= vload<P>(a), v= vload<P>(b);
   e= _mm256_add_epi64(e, _mm256_mul_epu32(u, v)), o= _mm256_add_epi64(o, _mm256_mul_epu32(_mm256_srli_epi64(u, 32), _mm256_srli_epi64(v, 32)));
   keep_order(e), keep_order(o);
  };
  const auto fold= [&](V& z) __attribute__((always_inline)) { z= _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(z, 32), rv), _mm256_blend_epi32(z, zero, 0xAA)); };
  // 和は 2^34 P 近くまであるので、P の倍数を足す還元では溢れる。2^32 で割った商どうしの差で求める。
  const auto reduce= [&](V e, V o) __attribute__((always_inline)) {
   const V p= _mm256_mul_epu32(_mm256_mul_epu32(e, inv), pv), q= _mm256_mul_epu32(_mm256_mul_epu32(o, inv), pv);
   return vlow<P>(_mm256_sub_epi32(vplus<P>(vlow<P>(_mm256_blend_epi32(_mm256_srli_epi64(e, 32), o, 0xAA)), pv), _mm256_blend_epi32(_mm256_srli_epi64(p, 32), q, 0xAA)));
  };
  for (int t= 0; t < BLOCK; t+= 16) {
   const u32 *a= words(f + t), *b= words(g + t);
   V e0= zero, o0= zero, e1= zero, o1= zero;
   for (int i= 0; i < count;) {
    for (const int end= std::min(count, i + FOLD); i < end; ++i) step(e0, o0, a + x[i], b + y[i]), step(e1, o1, a + x[i] + 8, b + y[i] + 8);
    if (i < count) fold(e0), fold(o0), fold(e1), fold(o1);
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
// graded (fused): grade s ごとに f と g を w^{s chi} で重みづけし、1 回の畳み込み (葉で積をまとめる
// Ntt::convolve_range) の先頭 n 項を w^{-s chi} / m で足す。写しの graded と同じ組み立て。
// chi の差は桁上がりの数だけずれるので、m >= k 回の和で、溢れた組は消える。
template <class Ntt, class K> std::vector<K> graded_fused(const std::vector<int>& dim, const std::vector<K>& f, const std::vector<K>& g) {
 constexpr unsigned P= ntt_internal::static_ntt_mod<K>::mod;
 using Row= Rows<P>;
 const int n= int(f.size());
 std::vector<K> c(n);
 if (dim.size() == 1) return Ntt::template convolve_range<K>(f.data(), n, g.data(), n, 0, n, c.data()), c;
 Grades<P> grade(dim, n);
 std::vector<K, alloc_internal::AllocNoInit<K>> work(3 * std::size_t(n));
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
 using Buf= std::vector<K, alloc_internal::AllocNoInit<K>>;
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
 Buf in(2 * std::size_t(size)), sum(size), work(std::size_t(3 * q) * gap);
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
namespace vec_op {
using V= __m256i;
using namespace neo_ntt_avx2_internal;

// x, y < P -> < P
template <unsigned P> inline V vadd(V x, V y) {
 const V s= _mm256_add_epi32(x, y);
 return _mm256_min_epu32(s, _mm256_sub_epi32(s, vsplat<P>(P)));
}
// x, y < P -> < P
template <unsigned P> inline V vsub(V x, V y) {
 const V d= _mm256_sub_epi32(x, y);
 return _mm256_min_epu32(d, _mm256_add_epi32(d, vsplat<P>(P)));
}
// x, y < P -> < P (Montgomery の R^{-1} が付く)
template <unsigned P> inline V vmul_mod(V x, V y) { return vcanon<P>(vmul<P>(x, y)); }
// lane v += lane w (w ⊂ v) の 3 変数の評価 (逆は差)。
template <unsigned P> inline V lane_sum(V x) {
 x= vadd<P>(x, _mm256_slli_epi64(x, 32));
 x= vadd<P>(x, _mm256_slli_si256(x, 8));
 return vadd<P>(x, _mm256_permute2x128_si256(x, x, 0x08));
}
template <unsigned P> inline V lane_diff(V x) {
 x= vsub<P>(x, _mm256_slli_epi64(x, 32));
 x= vsub<P>(x, _mm256_slli_si256(x, 8));
 return vsub<P>(x, _mm256_permute2x128_si256(x, x, 0x08));
}
// lane v に x[popcount(v)]
inline V by_popcount(const V* x) {
 const V low= _mm256_blend_epi32(x[0], x[1], 0x16);
 return _mm256_blend_epi32(_mm256_blend_epi32(low, x[2], 0x68), x[3], 0x80);
}
}  // namespace vec_op

// 点 p (2 の変数なら 0/1、3 の変数なら 0/1/2) での評価と補間の、行への寄与。
// 3 の変数は点 0 が 2 倍の値 (2F_0, F_1 - F_2, F_1 + F_2 - 2F_0) で返る。
inline constexpr int eval_count[2][3]= {{1, 2, 0}, {1, 3, 3}};
inline constexpr int eval_digit[2][3][3]= {{{0}, {0, 1}, {}}, {{0}, {0, 1, 2}, {0, 1, 2}}};
inline constexpr bool eval_neg[2][3][3]= {{{false}, {false, false}, {}}, {{false}, {false, false, false}, {false, true, false}}};
inline constexpr int inv_count[2][3]= {{2, 1, 0}, {2, 2, 2}};
inline constexpr int inv_digit[2][3][3]= {{{0, 1}, {1}, {}}, {{0, 2}, {1, 2}, {1, 2}}};
inline constexpr bool inv_neg[2][3][3]= {{{false, true}, {false}, {}}, {{false, true}, {false, false}, {true, false}}};

// 2 の変数を 3 つベクトルの 8 レーンに置き、残りをブロック (rank の配列が L2 に載る大きさ) と
// 上 (点ごとに回す) に分ける。係数の総次数 r の値が rank r に入る。
// ブロックと上の変数は、点での評価 (順) と補間 (逆) を rank の軸の上で回す。
template <unsigned P>
std::vector<ZMod<P>> ranked_convolve(const std::vector<int>& dim, const std::vector<ZMod<P>>& fin, const std::vector<ZMod<P>>& gin) {
 using V= __m256i;
 using namespace vec_op;
 const V zero= _mm256_setzero_si256();
 const int k= int(dim.size());
 std::size_t size= 1;
 for (int d: dim) size*= std::size_t(d);

 // 並び: 2 の変数を 3 つ先に、残りは入力の順
 std::vector<int> ord;
 ord.reserve(k);
 for (int l= 0; l < k && int(ord.size()) < 3; ++l)
  if (dim[l] == 2) ord.push_back(l);
 for (int l= 0; l < k; ++l)
  if (std::find(ord.begin(), ord.end(), l) == ord.end()) ord.push_back(l);
 std::vector<int> size_of(k);
 for (int j= 0; j < k; ++j) size_of[j]= dim[ord[j]];

 // 入力の番地へ直す置換 (our -> 入力)
 std::vector<u32> stride_in(k), step_our(k);
 {
  u32 s= 1;
  for (int l= 0; l < k; ++l) stride_in[l]= s, s*= u32(dim[l]);
 }
 for (int j= 0; j < k; ++j) step_our[j]= stride_in[ord[j]];
 std::vector<u32> perm(size);
 {
  std::vector<int> digit(k, 0);
  u32 off= 0;
  for (std::size_t i= 0; i < size; ++i) {
   perm[i]= off;
   for (int j= 0; j < k; ++j) {
    off+= step_our[j];
    if (++digit[j] < size_of[j]) break;
    digit[j]= 0, off-= step_our[j] * u32(size_of[j]);
   }
  }
 }
 bool identity= true;
 for (std::size_t i= 0; i < size && identity; ++i) identity= perm[i] == u32(i);
 // ZMod は [0, 2P) の値を持つので、必ず .val() で [0, P) に直してから写す (ベクトル演算は [0, P) を前提にする)。
 abuf fub, gub, cob;
 u32* fu= fub.assign(int(size)), *gu= gub.assign(int(size)), *co= cob.assign(int(size));
 std::fill(co, co + size, 0);
 if (identity) {
  for (std::size_t i= 0; i < size; ++i) fu[i]= fin[i].val(), gu[i]= gin[i].val();
 } else {
  for (std::size_t i= 0; i < size; ++i) fu[i]= fin[perm[i]].val(), gu[i]= gin[perm[i]].val();
 }

 int rank= 0, threes= 0;
 for (int j= 0; j < k; ++j) rank+= size_of[j] - 1, threes+= size_of[j] == 3;
 const bool two_only= threes == 0;

 // ブロックと上
 constexpr std::size_t kBlockBytes= 640u << 10;
 int bottom= 3;
 std::size_t bottom_size= 8;
 while (bottom < k && 8 * std::size_t(rank + 1) * bottom_size * std::size_t(size_of[bottom]) <= kBlockBytes)
  bottom_size*= size_of[bottom++];
 const std::size_t vectors= bottom_size / 8;
 const std::size_t top_size= size / bottom_size;
 int top_rank= 0;
 for (int j= bottom; j < k; ++j) top_rank+= size_of[j] - 1;
 const int planes= top_rank + 1;
 const std::size_t rp1= std::size_t(rank + 1);

 // ブロックの桁の和 (lane の 3 変数を除く)
 std::vector<u32> vsum(vectors, 0);
 {
  std::vector<int> digit(bottom, 0);
  int sum= 0;
  for (std::size_t u= 0; u < vectors; ++u) {
   vsum[u]= u32(sum);
   for (int j= 3; j < bottom; ++j) {
    if (++digit[j] < size_of[j]) {
     ++sum;
     break;
    }
    digit[j]= 0, sum-= size_of[j] - 1;
   }
  }
 }
 std::vector<std::size_t> vec_stride(k, 0);
 {
  std::size_t s= 1;
  for (int j= 3; j < bottom; ++j) vec_stride[j]= s, s*= std::size_t(size_of[j]);
 }

 // 上の点ごとの項 (行 = 上の桁が固定されたブロックの並び)
 struct Term {
  u32 row;
  bool negative;
  std::uint8_t rank;
 };
 std::vector<Term> eval_terms, inv_terms;
 std::vector<u32> eval_start{0}, inv_start{0};
 std::vector<int> zeros3;
 {
  std::vector<u32> row_stride(k, 0);
  {
   std::size_t s= bottom_size;
   for (int j= bottom; j < k; ++j) row_stride[j]= u32(s / bottom_size), s*= size_of[j];
  }
  std::vector<int> point(k, 0);
  std::vector<Term> ev, iv, next;
  for (std::size_t t= 0; t < top_size; ++t) {
   ev.assign(1, Term{0, false, 0}), iv.assign(1, Term{0, false, 0});
   int z= 0;
   for (int j= bottom; j < k; ++j) {
    const int p= point[j], is3= size_of[j] == 3 ? 1 : 0;
    if (is3 && p == 0) ++z;
    next.clear();
    for (const Term& x: ev)
     for (int e= 0; e < eval_count[is3][p]; ++e) {
      const int d= eval_digit[is3][p][e];
      next.push_back(Term{x.row + u32(d) * row_stride[j], x.negative != eval_neg[is3][p][e], std::uint8_t(x.rank + d)});
     }
    ev.swap(next);
    next.clear();
    for (const Term& x: iv)
     for (int e= 0; e < inv_count[is3][p]; ++e) {
      const int d= inv_digit[is3][p][e];
      next.push_back(Term{x.row + u32(d) * row_stride[j], x.negative != inv_neg[is3][p][e], std::uint8_t(x.rank + d)});
     }
    iv.swap(next);
   }
   eval_terms.insert(eval_terms.end(), ev.begin(), ev.end()), eval_start.push_back(u32(eval_terms.size()));
   inv_terms.insert(inv_terms.end(), iv.begin(), iv.end()), inv_start.push_back(u32(inv_terms.size()));
   zeros3.push_back(z);
   for (int j= bottom; j < k && ++point[j] == size_of[j]; ++j) point[j]= 0;
  }
 }

 // A, B, pf は V の配列として 32 byte にそろえた領域に置く (std::vector<V> のそろえ方は環境に依る)。
 abuf Ab, Bb, pfb;
 V* A= reinterpret_cast<V*>(Ab.assign(int(rp1 * vectors * 8)));
 V* B= reinterpret_cast<V*>(Bb.assign(int(rp1 * vectors * 8)));
 V* pf= reinterpret_cast<V*>(pfb.assign(int(std::size_t(planes) * vectors * 8)));
 abuf pfdb;
 u32* pfd= pfdb.assign(int(std::size_t(planes) * vectors * 8));  // 面の作業
 const std::size_t pfd_size= std::size_t(planes) * vectors * 8;
 const auto add_row= [&](u32* dst, const u32* src, bool negative, std::size_t count) {
  if (negative)
   for (std::size_t u= 0; u < count; ++u) vstore<P>(dst + 8 * u, vsub<P>(vload<P>(dst + 8 * u), vload<P>(src + 8 * u)));
  else
   for (std::size_t u= 0; u < count; ++u) vstore<P>(dst + 8 * u, vadd<P>(vload<P>(dst + 8 * u), vload<P>(src + 8 * u)));
 };

 for (std::size_t t= 0; t < top_size; ++t) {
  // 評価 (上の点 t の行の ± の和。rank = 係数の総次数)
  std::fill(pfd, pfd + pfd_size, 0);
  for (u32 i= eval_start[t]; i < eval_start[t + 1]; ++i) {
   const Term& e= eval_terms[i];
   add_row(pfd + std::size_t(e.rank) * vectors * 8, fu + std::size_t(e.row) * bottom_size, e.negative, vectors);
  }
  for (std::size_t u= 0, pe= std::size_t(planes) * vectors; u < pe; ++u) pf[u]= vload<P>(pfd + 8 * u);
  // spread: A[u][r] の lane v に plane[r - d(u) - popcount(v)]、lane の 3 変数は評価済み
  for (std::size_t u= 0; u < vectors; ++u) {
   V* a= A + u * rp1;
   const int d= int(vsum[u]), last= std::min<int>(rank, d + planes + 2);
   for (int r= 0; r < d; ++r) a[r]= zero;
   for (int r= d; r <= last; ++r) {
    V q[4];
    for (int g= 0; g < 4; ++g) {
     const int rho= r - d - g;
     q[g]= (0 <= rho && rho < planes) ? pf[std::size_t(rho) * vectors + u] : zero;
    }
    a[r]= lane_sum<P>(by_popcount(q));
   }
   for (int r= last + 1; r <= rank; ++r) a[r]= zero;
  }
  std::fill(pfd, pfd + pfd_size, 0);
  for (u32 i= eval_start[t]; i < eval_start[t + 1]; ++i) {
   const Term& e= eval_terms[i];
   add_row(pfd + std::size_t(e.rank) * vectors * 8, gu + std::size_t(e.row) * bottom_size, e.negative, vectors);
  }
  for (std::size_t u= 0, pe= std::size_t(planes) * vectors; u < pe; ++u) pf[u]= vload<P>(pfd + 8 * u);
  for (std::size_t u= 0; u < vectors; ++u) {
   V* b= B + u * rp1;
   const int d= int(vsum[u]), last= std::min<int>(rank, d + planes + 2);
   for (int r= 0; r < d; ++r) b[r]= zero;
   for (int r= d; r <= last; ++r) {
    V q[4];
    for (int g= 0; g < 4; ++g) {
     const int rho= r - d - g;
     q[g]= (0 <= rho && rho < planes) ? pf[std::size_t(rho) * vectors + u] : zero;
    }
    b[r]= lane_sum<P>(by_popcount(q));
   }
   for (int r= last + 1; r <= rank; ++r) b[r]= zero;
  }
  // ブロックの変数の評価 (順)。rank は変えない (総次数は変数の値に依らない)。
  // 3 の変数が無ければ評価の行は点 0 の側 (d の小さい側) に広がるだけなので、上は max(d) + planes + 2 まで回す。
  // 3 の変数があると 3 点の変換が点 2 の行を点 1 に混ぜる (d が 1 下がる向き) ので、rank の全範囲を回す。
  for (int j= 3; j < bottom; ++j) {
   const std::size_t sj= vec_stride[j];
   const std::size_t group= sj * std::size_t(size_of[j]);
   for (int pass= 0; pass < 2; ++pass)
    for (std::size_t base= 0; base < vectors; base+= group)
     for (std::size_t q= 0; q < sj; ++q) {
      V* p0= (pass ? B : A) + (base + q) * rp1;
      V* p1= p0 + sj * rp1;
      if (size_of[j] == 2) {
       const int hi= two_only ? std::min<int>(rank, int(vsum[base + q + sj]) + planes + 2) : rank;
       for (int r= 0; r <= hi; ++r) p1[r]= vadd<P>(p0[r], p1[r]);
      } else {
       V* p2= p1 + sj * rp1;
       for (int r= 0; r <= rank; ++r) {
        const V s= vadd<P>(p0[r], p2[r]);
        p2[r]= vsub<P>(s, p1[r]), p1[r]= vadd<P>(s, p1[r]);
       }
      }
     }
  }
  // 点ごとの rank の積 (in place、r は降順)。2 の変数だけなら、点ごとの積の次数は 2 (d(u) + planes + 2) までで、
  // 読まれる rank は d(u) 以上なので、その範囲だけ回す。3 の変数があるときは積の補間で下へ 1 段下がるので全範囲。
  for (std::size_t u= 0; u < vectors; ++u) {
   V* a= A + u * rp1;
   const V* b= B + u * rp1;
   const int d= int(vsum[u]);
   const int top= two_only ? std::min<int>(rank, 2 * (d + planes + 2)) : rank;
   const int low= two_only ? d : 0;
   for (int r= top; r >= low; --r) {
    V s= vmul_mod<P>(a[0], b[r]);
    for (int i= 1; i <= r; ++i) s= vlow<P>(_mm256_add_epi32(s, vmul_mod<P>(a[i], b[r - i])));
    a[r]= vcanon<P>(s);  // 2P 未満 -> P 未満 (このあとの加減は [0, P) を前提にする)
   }
  }
  // ブロックの変数の補間 (逆)。2 の変数だけなら読まれる rank は [d(u), ...] 以上なので、その和の下から回す。
  for (int j= bottom - 1; j >= 3; --j) {
   const std::size_t sj= vec_stride[j];
   const std::size_t group= sj * std::size_t(size_of[j]);
   for (std::size_t base= 0; base < vectors; base+= group)
    for (std::size_t q= 0; q < sj; ++q) {
     V* p0= A + (base + q) * rp1;
     V* p1= p0 + sj * rp1;
     if (size_of[j] == 2) {
      const int lo= two_only ? int(vsum[base + q]) : 0;
      for (int r= lo; r <= rank; ++r) p1[r]= vsub<P>(p1[r], p0[r]);
     } else {
      V* p2= p1 + sj * rp1;
      for (int r= 0; r <= rank; ++r) {
       const V f0= vadd<P>(p0[r], p0[r]), f1= p1[r], f2= p2[r];
       p0[r]= f0, p1[r]= vsub<P>(f1, f2), p2[r]= vsub<P>(vadd<P>(f1, f2), f0);
      }
     }
    }
  }
  // gather: plane[rho][u] の lane v に rank d + rho + popcount(v) の値
  for (std::size_t u= 0, pe= std::size_t(planes) * vectors; u < pe; ++u) pf[u]= zero;
  for (std::size_t u= 0; u < vectors; ++u) {
   const V* a= A + u * rp1;
   const int d= int(vsum[u]), last= std::min<int>(rank, d + planes + 2);
   V m[32];
   for (int r= d; r <= last; ++r) m[r - d]= lane_diff<P>(a[r]);
   for (int t2= last - d + 1; t2 <= planes + 2; ++t2) m[t2]= zero;
   for (int rho= 0; rho < planes; ++rho) pf[std::size_t(rho) * vectors + u]= by_popcount(m + rho);
  }
  // 3 の変数の補間は 2 倍の値を返すので、点 0 の面に 2^z を掛けてそろえる
  if (const int z= zeros3[t]) {
   const V factor= vsplat<P>(smont<P>(u32(1u << z) % P));
   for (std::size_t u= 0, pe= std::size_t(planes) * vectors; u < pe; ++u) pf[u]= vmul_mod<P>(pf[u], factor);
  }
  // 上の変数の補間: c の行に ± 面を足す
  for (u32 i= inv_start[t]; i < inv_start[t + 1]; ++i) {
   const Term& e= inv_terms[i];
   u32* dst= co + std::size_t(e.row) * bottom_size;
   const V* src= pf + std::size_t(e.rank) * vectors;
   if (e.negative)
    for (std::size_t u= 0; u < vectors; ++u) vstore<P>(dst + 8 * u, vsub<P>(vload<P>(dst + 8 * u), src[u]));
   else
    for (std::size_t u= 0; u < vectors; ++u) vstore<P>(dst + 8 * u, vadd<P>(vload<P>(dst + 8 * u), src[u]));
  }
 }
 // 積は 2^-32 を 1 つ持ち、3 の変数の補間が 2 を 1 つ持つ
 {
  const u32 inv2= (P + 1) / 2;
  const u32 c= u32(u64(mc<P>::r) * spow<P>(inv2, u32(threes)) % P);
  const V cv= vsplat<P>(smont<P>(c));
  for (std::size_t i= 0; i + 8 <= size; i+= 8) vstore<P>(co + i, vmul_mod<P>(vload<P>(co + i), cv));
  for (std::size_t i= size & ~std::size_t(7); i < size; ++i) co[i]= smul<P>(co[i], smont<P>(c));
 }
 std::vector<ZMod<P>> out(size);
 if (identity) {
  for (std::size_t i= 0; i < size; ++i) out[i]= ZMod<P>::raw(co[i]);
 } else {
  for (std::size_t i= 0; i < size; ++i) out[perm[i]]= ZMod<P>::raw(co[i]);
 }
 return out;
}
#endif  // NEO_MULTIVARIATE_VEC

// graded の既定。grade ごとの畳み込み (fused) を x86 でも arm (SIMDe) でも同じ道で使う
// (arm ではクラス形より 1.47 倍遅いが、決まりどおり同じ道にする)。grade の法が取れない形はクラス形に回す。
template <class Ntt, class K> std::vector<K> graded(const std::vector<int>& dim, const std::vector<K>& f, const std::vector<K>& g) {
#if defined(NEO_MULTIVARIATE_FUSED)
 constexpr unsigned P= ntt_internal::static_ntt_mod<K>::mod;
 if (grade_modulus<P>(dim.size()) > 0) return graded_fused<Ntt, K>(dim, f, g);
#endif
 return graded_class<Ntt, K>(dim, f, g);
}
}  // namespace multivariate_internal

template <class Ntt, class K> std::vector<K> multivariate_convolve(const std::vector<int>& dim, const std::vector<K>& f, const std::vector<K>& g) {
 static_assert(ntt_internal::static_ntt_mod<K>::value, "多変数の畳み込みは、法がコンパイル時に決まった ntt_friendly な ZMod だけ");
 constexpr unsigned P= ntt_internal::static_ntt_mod<K>::mod;
 std::size_t n= 1;
 for (int d: dim) n*= std::size_t(d);
 assert(f.size() == n && g.size() == n);
 if (dim.empty()) return {f[0] * g[0]};
 if (n == 0) return {};
 if (multivariate_internal::ranked_fits(dim)) {
#if defined(NEO_MULTIVARIATE_VEC)
  return multivariate_internal::ranked_convolve<P>(dim, f, g);
#else
  return multivariate_internal::graded_class<Ntt, K>(dim, f, g);
#endif
 }
 const auto plan= multivariate_internal::plan_split<P>(dim, n);
 if (plan.cost < multivariate_internal::graded_cost<P>(dim, n)) return multivariate_internal::split_convolve<Ntt, K>(dim, f, g, plan.outer);
 return multivariate_internal::graded<Ntt, K>(dim, f, g);
}
