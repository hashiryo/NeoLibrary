#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/geo/Point.hpp"
#include "neo/base/core/util/simd.hpp"
// 三角形の内部 (境界を除く) にある b の点の数を、a の 3 点の添字のクエリごとに返す。O(N^2 M + Q) 時間、O(N^2) メモリ。
// 点を辞書順に並べ、a の 2 点 i < j について、辞書順で i と j の間にある b の点のうち、直線 i j より下にあるものと、直線の上にあるものを数えておく。
// i < j < k の三角形では、j が辺 i k の上側なら (i j の下) + (j k の下) - (i k の下) - (i k の上)、下側ならその逆で、j と同じ座標の点も引く。
namespace count_points_in_triangle_internal {
struct Count {
 int below= 0, on= 0;
};
// p[k] - a_i の座標が x[k]、y[k] の点のうち、l <= k < r で、原点と (dx, dy) を通る直線より下にあるものと、直線の上にあるもの。座標は 32 bit に収まる。
inline Count count(const long long* x, const long long* y, int l, int r, long long dx, long long dy) {
 const __m256i u= _mm256_set1_epi64x(dx), v= _mm256_set1_epi64x(dy);
 __m256i s= _mm256_setzero_si256(), t= s;
 for(; l + 4 <= r; l+= 4) {
  const __m256i a= _mm256_mul_epi32(_mm256_loadu_si256((const __m256i*)(x + l)), v), b= _mm256_mul_epi32(_mm256_loadu_si256((const __m256i*)(y + l)), u);
  s= _mm256_sub_epi64(s, _mm256_cmpgt_epi64(a, b)), t= _mm256_sub_epi64(t, _mm256_cmpeq_epi64(a, b));
 }
 alignas(32) long long c[8];
 _mm256_store_si256((__m256i*)c, s), _mm256_store_si256((__m256i*)(c + 4), t);
 Count z{int(c[0] + c[1] + c[2] + c[3]), int(c[4] + c[5] + c[6] + c[7])};
 for(; l < r; ++l) z.below+= x[l] * dy > y[l] * dx, z.on+= x[l] * dy == y[l] * dx;
 return z;
}
}
template <class K> std::vector<int> count_points_in_triangle(const std::vector<Point<K>>& a, const std::vector<Point<K>>& b, const std::vector<std::array<int, 3>>& qs) {
 using count_points_in_triangle_internal::Count;
 const int n= int(a.size()), m= int(b.size());
 std::vector<int> ord(n), rank(n), lo(n), hi(n);
 std::iota(ord.begin(), ord.end(), 0);
 std::sort(ord.begin(), ord.end(), [&](int i, int j) { return a[i] < a[j]; });
 auto p= b;
 std::sort(p.begin(), p.end());
 std::vector<Point<K>> s(n);  // 辞書順に並べた a
 for(int i= 0; i < n; ++i) {
  s[i]= a[ord[i]], rank[ord[i]]= i;
  lo[i]= int(std::lower_bound(p.begin(), p.end(), s[i]) - p.begin()), hi[i]= int(std::upper_bound(p.begin(), p.end(), s[i]) - p.begin());
 }
 std::vector<Count> cnt(std::size_t(n) * n);
 // 座標の差が 32 bit に収まるなら、64 bit の積を 4 個ずつ比べる。
 bool narrow= std::is_integral_v<K>;
 if constexpr(std::is_integral_v<K>)
  if(n) {
   K x0= s[0].x, x1= x0, y0= s[0].y, y1= y0;
   for(const auto* v: {&s, &p})
    for(const auto& q: *v) x0= std::min(x0, q.x), x1= std::max(x1, q.x), y0= std::min(y0, q.y), y1= std::max(y1, q.y);
   narrow= wide_t<K>(x1) - x0 <= 0x7FFFFFFF && wide_t<K>(y1) - y0 <= 0x7FFFFFFF;
  }
 std::vector<long long> x(narrow ? m : 0), y(narrow ? m : 0);
 for(int i= 0; i < n; ++i) {
  if constexpr(std::is_integral_v<K>)
   if(narrow) {
    for(int k= hi[i]; k < m; ++k) x[k]= (long long)p[k].x - s[i].x, y[k]= (long long)p[k].y - s[i].y;
    for(int j= i + 1; j < n; ++j) cnt[std::size_t(i) * n + j]= count_points_in_triangle_internal::count(x.data(), y.data(), hi[i], lo[j], (long long)s[j].x - s[i].x, (long long)s[j].y - s[i].y);
    continue;
   }
  for(int j= i + 1; j < n; ++j)
   for(int k= hi[i]; k < lo[j]; ++k) {
    const int c= sgn(cross(s[j] - s[i], p[k] - s[i]));
    cnt[std::size_t(i) * n + j].below+= c < 0, cnt[std::size_t(i) * n + j].on+= c == 0;
   }
 }
 std::vector<int> ans(qs.size());
 for(std::size_t q= 0; q < qs.size(); ++q) {
  int i= rank[qs[q][0]], j= rank[qs[q][1]], k= rank[qs[q][2]];
  if(i > j) std::swap(i, j);
  if(j > k) std::swap(j, k);
  if(i > j) std::swap(i, j);
  const Count &f= cnt[std::size_t(i) * n + j], &g= cnt[std::size_t(j) * n + k], &h= cnt[std::size_t(i) * n + k];
  const int c= narrow ? [&] {
   if constexpr(std::is_integral_v<K>) {
    const long long u= ((long long)s[k].x - s[i].x) * ((long long)s[j].y - s[i].y), v= ((long long)s[k].y - s[i].y) * ((long long)s[j].x - s[i].x);
    return (u > v) - (u < v);
   } else return 0;
  }() : sgn(cross(s[k] - s[i], s[j] - s[i]));
  if(c > 0) ans[q]= f.below + g.below - h.below - h.on;
  else if(c < 0) ans[q]= h.below - f.below - f.on - g.below - g.on - (hi[j] - lo[j]);
 }
 return ans;
}
