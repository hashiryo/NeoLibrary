#pragma once
#include "neo/base/core/util/simd.hpp"
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <limits>
#include <optional>
#include <ranges>
#include <type_traits>
#include <utility>
#include <vector>
// 巡回セールスマン問題 (すべての頂点をちょうど 1 度通って出発点へ戻る閉路の最小) と、始点と終点を決めない
// ハミルトン路の最小を、Held–Karp のビット DP で求める。距離の行列 d (n 行 n 列、有向) を受け取る。d[i][j] は
// i から j への辺の重みで、辺が無い所は INF = std::numeric_limits<T>::max() / 4 以上の値を入れる。重みは負でもよく、
// 道の途中の和も含めて 1 本の巡回 (ハミルトン路) の和が T に収まること。和が INF 以上になる入力では、届かないものとして
// 扱われる (途中の和が INF 以上になった道は、そのあとに負の重みを足しても届かないものとする)。
//   traveling_salesman(n, d)           -> std::optional<T>                        最小の巡回のコスト
//   traveling_salesman_with_order(n, d)-> std::optional<TravelingSalesman<T>>    コストと巡回の順 (0 から始まる)
//   hamiltonian_path(n, d)             -> std::optional<T>                        始点と終点を決めない最小のハミルトン路のコスト
//   hamiltonian_path_with_order(n, d)  -> std::optional<HamiltonianPath<T>>       コストと通る順
// 巡回は始点を 0 に固定してよい (閉路を回しても和は変わらない)。
//
// dp[S][v] を「S の頂点をちょうど 1 度通って v で終わる道の最小」とする。S から v を外した部分集合 S' の
// dp[S'][u] + d[u][v] の u についての最小が dp[S][v] で、S を小さい順に見れば S' は先に埋まっている。
// 巡回は 0 を S に入れず、0 から出て v で終わる道だけを持つ (状態が半分になる)。ハミルトン路は S にすべての
// 頂点を入れ、1 頂点の S の dp を 0 から始める。
// 遷移の u の最小は、列 d[u][v] を転置して v 行に並べておき、dp[S'] の行と並べて足して min を取る。
// 行の幅は 8 (T が 4 byte) か 4 (8 byte) の倍数に広げ、はみ出した所は INF にして、端数を分岐なしで読む。
// 整数と浮動小数点数は AVX2 (arm などは SIMDe) の 8 列か 4 列ずつ、ほかの型はスカラーで回す。
// 負の重みがあるときは、INF の所を足さないよう列を選ってから足す (INF + 負 < INF になるため)。
// 状態は、巡回で 2^(n-1) n 個、ハミルトン路で 2^n n 個。T が 8 byte なら n = 20 で巡回が 84 MB ほど、
// ハミルトン路が 168 MB ほど (4 byte なら巡回が 50 MB ほど、ハミルトン路が 101 MB ほど)。
template <class T> struct TravelingSalesman {
 T cost;
 std::vector<int> order;  // 巡回の順。order[0] == 0 で、order.back() から order[0] へ戻る
};
template <class T> struct HamiltonianPath {
 T cost;
 std::vector<int> order;  // 通る順
};
namespace tour_internal {
template <class T> constexpr T inf_v= std::numeric_limits<T>::max() / 4;
// 1 行を何列ずつ SIMD で読むか。4 byte は 8 列、8 byte は 4 列、それ以外はスカラー (1 列)。
template <class T> constexpr int lanes_v= std::is_arithmetic_v<T> ? (sizeof(T) == 4 ? 8 : sizeof(T) == 8 ? 4 : 1) : 1;
#ifdef NEO_SIMD
[[gnu::always_inline]] inline int hmin_i32(__m256i x) {
 __m128i a= _mm_min_epi32(_mm256_castsi256_si128(x), _mm256_extracti128_si256(x, 1));
 a= _mm_min_epi32(a, _mm_shuffle_epi32(a, 0x4E));
 a= _mm_min_epi32(a, _mm_shuffle_epi32(a, 0xB1));
 return _mm_cvtsi128_si32(a);
}
[[gnu::always_inline]] inline long long hmin_i64(__m256i x) {
 alignas(32) long long b[4];
 _mm256_store_si256((__m256i*)b, x);
 return std::min(std::min(b[0], b[1]), std::min(b[2], b[3]));
}
#endif
// a と b の同じ列の和の最小。どちらも同じ幅 w で、w は lanes_v<T> の倍数。MASK なら、どちらかが INF の列は
// 足さずに INF にする (負の重みがあると INF + 負 < INF になり、届かない所が届く扱いになるため)。
// MASK でないときは、どちらの値も INF 以下なので和は INF + INF <= max / 2 に収まる。
template <class T, bool MASK> [[gnu::always_inline]] inline T min_plus(const T* a, const T* b, int w) {
 if constexpr(std::is_integral_v<T> && std::is_signed_v<T> && sizeof(T) == 4) {
#ifdef NEO_SIMD
  const __m256i INFV= _mm256_set1_epi32((int)inf_v<T>);
  __m256i acc= INFV;
  for(int i= 0; i < w; i+= 8) {
   const __m256i x= _mm256_loadu_si256((const __m256i*)(a + i));
   const __m256i y= _mm256_loadu_si256((const __m256i*)(b + i));
   __m256i s= _mm256_add_epi32(x, y);
   if constexpr(MASK) s= _mm256_blendv_epi8(INFV, s, _mm256_and_si256(_mm256_cmpgt_epi32(INFV, x), _mm256_cmpgt_epi32(INFV, y)));
   acc= _mm256_min_epi32(acc, s);
  }
  return (T)hmin_i32(acc);
#else
  T best= inf_v<T>;
  for(int i= 0; i < w; ++i) {
   if constexpr(MASK)
    if(a[i] >= inf_v<T> || b[i] >= inf_v<T>) continue;
   best= std::min(best, a[i] + b[i]);
  }
  return best;
#endif
 } else if constexpr(std::is_integral_v<T> && std::is_signed_v<T> && sizeof(T) == 8) {
#ifdef NEO_SIMD
  const __m256i INFV= _mm256_set1_epi64x((long long)inf_v<T>);
  __m256i acc= INFV;
  for(int i= 0; i < w; i+= 4) {
   const __m256i x= _mm256_loadu_si256((const __m256i*)(a + i));
   const __m256i y= _mm256_loadu_si256((const __m256i*)(b + i));
   __m256i s= _mm256_add_epi64(x, y);
   if constexpr(MASK) s= _mm256_blendv_epi8(INFV, s, _mm256_and_si256(_mm256_cmpgt_epi64(INFV, x), _mm256_cmpgt_epi64(INFV, y)));
   // 64 bit の min は AVX2 に無いので、acc > s の所を s で置き換える。
   acc= _mm256_blendv_epi8(acc, s, _mm256_cmpgt_epi64(acc, s));
  }
  return (T)hmin_i64(acc);
#else
  T best= inf_v<T>;
  for(int i= 0; i < w; ++i) {
   if constexpr(MASK)
    if(a[i] >= inf_v<T> || b[i] >= inf_v<T>) continue;
   best= std::min(best, a[i] + b[i]);
  }
  return best;
#endif
 } else if constexpr(std::is_same_v<T, float>) {
#ifdef NEO_SIMD
  const __m256 INFV= _mm256_set1_ps(inf_v<T>);
  __m256 acc= INFV;
  for(int i= 0; i < w; i+= 8) {
   const __m256 x= _mm256_loadu_ps(a + i), y= _mm256_loadu_ps(b + i);
   __m256 s= _mm256_add_ps(x, y);
   if constexpr(MASK) s= _mm256_blendv_ps(INFV, s, _mm256_and_ps(_mm256_cmp_ps(x, INFV, _CMP_LT_OQ), _mm256_cmp_ps(y, INFV, _CMP_LT_OQ)));
   acc= _mm256_min_ps(acc, s);
  }
  alignas(32) float buf[8];
  _mm256_store_ps(buf, acc);
  float best= buf[0];
  for(int i= 1; i < 8; ++i) best= std::min(best, buf[i]);
  return best;
#else
  T best= inf_v<T>;
  for(int i= 0; i < w; ++i) {
   if constexpr(MASK)
    if(a[i] >= inf_v<T> || b[i] >= inf_v<T>) continue;
   best= std::min(best, a[i] + b[i]);
  }
  return best;
#endif
 } else if constexpr(std::is_same_v<T, double>) {
#ifdef NEO_SIMD
  const __m256d INFV= _mm256_set1_pd((double)inf_v<T>);
  __m256d acc= INFV;
  for(int i= 0; i < w; i+= 4) {
   const __m256d x= _mm256_loadu_pd(a + i), y= _mm256_loadu_pd(b + i);
   __m256d s= _mm256_add_pd(x, y);
   if constexpr(MASK) s= _mm256_blendv_pd(INFV, s, _mm256_and_pd(_mm256_cmp_pd(x, INFV, _CMP_LT_OQ), _mm256_cmp_pd(y, INFV, _CMP_LT_OQ)));
   acc= _mm256_min_pd(acc, s);
  }
  alignas(32) double buf[4];
  _mm256_store_pd(buf, acc);
  return std::min(std::min(buf[0], buf[1]), std::min(buf[2], buf[3]));
#else
  T best= inf_v<T>;
  for(int i= 0; i < w; ++i) {
   if constexpr(MASK)
    if(a[i] >= inf_v<T> || b[i] >= inf_v<T>) continue;
   best= std::min(best, a[i] + b[i]);
  }
  return best;
#endif
 } else {
  T best= inf_v<T>;
  for(int i= 0; i < w; ++i) {
   if(a[i] >= inf_v<T> || b[i] >= inf_v<T>) continue;
   best= std::min(best, a[i] + b[i]);
  }
  return best;
 }
}
// d を転置して、行 v に d[*][v] を並べる。row v の列 u が d[u][v]。INF 以上の所は INF にそろえる。
// 負の重みがあるかを neg に返す。
template <class T, class Dist> std::vector<T> transposed(int n, int w, const Dist& d, bool& neg) {
 std::vector<T> dt((std::size_t)n * w, inf_v<T>);
 neg= false;
 for(int v= 0; v < n; ++v) {
  T* row= dt.data() + (std::size_t)v * w;
  for(int u= 0; u < n; ++u) {
   const T x= (T)d[u][v];
   if(x < inf_v<T>) {
    row[u]= x;
    if(x < T(0)) neg= true;
   }
  }
 }
 return dt;
}
// TOUR なら始点を 0 に固定した巡回、そうでなければ始点と終点を決めないハミルトン路の dp を埋める。
template <bool TOUR, bool MASK, class T>
void fill_dp(std::vector<T>& dp, const std::vector<T>& dt, int n, int k, int w) {
 const std::size_t rows= std::size_t(1) << k;
 if constexpr(TOUR) dp[0]= 0;
 else
  for(int v= 0; v < n; ++v) dp[((std::size_t)1 << v) * w + v]= 0;
 for(std::size_t S= 1; S < rows; ++S) {
  if constexpr(!TOUR)
   if((S & (S - 1)) == 0) continue;
  T* row= dp.data() + S * w;
  for(std::size_t rest= S; rest; rest&= rest - 1) {
   const int b= __builtin_ctzll(rest);
   const int v= TOUR ? b + 1 : b;
   const T* src= dp.data() + (S ^ ((std::size_t)1 << b)) * w;
   row[v]= min_plus<T, MASK>(src, dt.data() + (std::size_t)v * w, w);
  }
 }
}
// TOUR なら始点を 0 に固定した巡回、そうでなければ始点と終点を決めないハミルトン路を求める。
// ORDER なら順も作る。返すのは {コスト, 順}。届かないときは std::nullopt。
template <bool TOUR, bool ORDER, class Dist>
std::optional<std::pair<std::ranges::range_value_t<std::ranges::range_value_t<Dist>>, std::vector<int>>> solve(int n, const Dist& d) {
 using T= std::ranges::range_value_t<std::ranges::range_value_t<Dist>>;
 static_assert(std::is_signed_v<T> && (std::is_integral_v<T> || std::is_floating_point_v<T>), "T は符号つきの整数か浮動小数点数にしてください");
 assert(n >= 0 && n <= 40);  // 1 << n が size_t に収まる範囲。n = 30 でも記憶域が足りない
 assert((int)std::ranges::size(d) >= n);
 const T INF= inf_v<T>;
 if(n <= 0) return std::pair<T, std::vector<int>>{T(0), {}};
 if(n == 1) return std::pair<T, std::vector<int>>{T(0), {0}};
 const int w= (n + lanes_v<T> - 1) / lanes_v<T> * lanes_v<T>;
 bool neg;
 const std::vector<T> dt= transposed<T>(n, w, d, neg);
 // 巡回は 0 を S に入れない (bit b が頂点 b + 1)。ハミルトン路は bit v が頂点 v。
 const int k= TOUR ? n - 1 : n;
 const std::size_t rows= std::size_t(1) << k, full= rows - 1;
 std::vector<T> dp(rows * w, INF);
 if(neg) fill_dp<TOUR, true>(dp, dt, n, k, w);
 else fill_dp<TOUR, false>(dp, dt, n, k, w);
 const T* last= dp.data() + full * w;
 T best= INF;
 int bv= -1;
 if constexpr(TOUR) {
  const T* back= dt.data();  // row 0 の列 v が d[v][0]
  for(int v= 1; v < n; ++v) {
   if(last[v] >= INF || back[v] >= INF) continue;
   const T c= last[v] + back[v];
   if(c < best) best= c, bv= v;
  }
 } else {
  for(int v= 0; v < n; ++v)
   if(last[v] < best) best= last[v], bv= v;
 }
 if(bv < 0 || best >= INF) return std::nullopt;
 std::vector<int> order;
 if constexpr(ORDER) {
  order.reserve(n);
  std::size_t S= full;
  int v= bv;
  while(true) {
   order.push_back(v);
   std::size_t S2;
   if constexpr(TOUR) {
    S2= S ^ ((std::size_t)1 << (v - 1));
    if(S2 == 0) {
     order.push_back(0);
     break;
    }
   } else {
    if(S == ((std::size_t)1 << v)) break;
    S2= S ^ ((std::size_t)1 << v);
   }
   // dp[S][v] を作った u を探す。足し算の順も同じなので、浮動小数点数でも等号で比べられる。
   const T target= dp[S * w + v];
   const T* src= dp.data() + S2 * w;
   const T* col= dt.data() + (std::size_t)v * w;
   int u= -1;
   for(int x= 0; x < n; ++x)
    if(src[x] < INF && col[x] < INF && src[x] + col[x] == target) {
     u= x;
     break;
    }
   assert(u >= 0);
   S= S2, v= u;
  }
  std::reverse(order.begin(), order.end());
 }
 return std::pair<T, std::vector<int>>{best, std::move(order)};
}
}  // namespace tour_internal
// 最小の巡回のコスト。届かないときは std::nullopt。
template <class Dist> std::optional<std::ranges::range_value_t<std::ranges::range_value_t<Dist>>> traveling_salesman(int n, const Dist& d) {
 auto r= tour_internal::solve<true, false>(n, d);
 if(!r) return std::nullopt;
 return std::move(r->first);
}
// 最小の巡回のコストと、0 から始まる巡回の順。
template <class Dist> std::optional<TravelingSalesman<std::ranges::range_value_t<std::ranges::range_value_t<Dist>>>> traveling_salesman_with_order(int n, const Dist& d) {
 auto r= tour_internal::solve<true, true>(n, d);
 if(!r) return std::nullopt;
 return TravelingSalesman<std::ranges::range_value_t<std::ranges::range_value_t<Dist>>>{std::move(r->first), std::move(r->second)};
}
// 始点と終点を決めない最小のハミルトン路のコスト。届かないときは std::nullopt。
template <class Dist> std::optional<std::ranges::range_value_t<std::ranges::range_value_t<Dist>>> hamiltonian_path(int n, const Dist& d) {
 auto r= tour_internal::solve<false, false>(n, d);
 if(!r) return std::nullopt;
 return std::move(r->first);
}
// 始点と終点を決めない最小のハミルトン路のコストと、通る順。
template <class Dist> std::optional<HamiltonianPath<std::ranges::range_value_t<std::ranges::range_value_t<Dist>>>> hamiltonian_path_with_order(int n, const Dist& d) {
 auto r= tour_internal::solve<false, true>(n, d);
 if(!r) return std::nullopt;
 return HamiltonianPath<std::ranges::range_value_t<std::ranges::range_value_t<Dist>>>{std::move(r->first), std::move(r->second)};
}
