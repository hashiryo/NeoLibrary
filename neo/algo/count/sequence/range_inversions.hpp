#pragma once
#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/util/radix_sort.hpp"
#include "neo/base/core/util/simd.hpp"
// 静的な列の区間の転倒数を、先に集めたクエリについてまとめて求める。qs[i] = (l, r) に、l <= i < j < r かつ a[i] > a[j] の組の数を返す。
// 等しい値は添字の小さい順に並べて順位を付けると、順位は順列になり、等しい値の組は転倒に入らない。順位を R とする。
//   [l, r) の転倒数 = [0, r) の転倒数 - [0, l) の転倒数 - (i < l <= j < r かつ R[i] > R[j] の組の数)
// 右端 r を左から順に進め、位置 i ごとに c[i] = (j < r かつ R[j] < R[i] の j の数) を持つ。最後の項は、c[0] から c[l - 1] の和から l (l - 1) / 2 を引いたものになる。
// r を 1 つ進めると、順位が R[r] より大きい位置の c が 1 ずつ増える。順位を B 個ずつの塊に分け、塊ごと増える分は tag に、端の塊の分は位置ごとの val に足す。
// 和は、位置を C 個ずつの塊に分けて、塊ごとの val の和と、塊の先頭より前で各順位の塊に入る位置の数 cnt と tag の積から求める。どちらも O(sqrt(n))。
namespace range_inversions_internal {
inline long long sum8(__m256i x) {
 alignas(32) int v[8];
 _mm256_store_si256((__m256i*)v, x);
 long long s= 0;
 for(int y: v) s+= unsigned(y);
 return s;
}
}
template <class T> std::vector<long long> range_inversions(const std::vector<T>& a, const std::vector<std::pair<int, int>>& qs) {
 using namespace range_inversions_internal;
 const int n= int(a.size()), q= int(qs.size());
 std::vector<long long> ans(q);
 if(!n) return ans;
 std::vector<std::pair<T, int>> o(n);
 for(int i= 0; i < n; ++i) o[i]= {a[i], i};
 if constexpr(std::is_integral_v<T> && sizeof(T) <= 8) radix_sort(o, [](const auto& e) { return e.first; });
 else std::stable_sort(o.begin(), o.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
 const int lb= std::max(4, int(std::bit_width(unsigned(n))) / 2), lc= lb;  // B = 2^lb、C = 2^lc
 const int kb= ((n >> lb) + 8) & ~7, kc= (n >> lc) + 1;  // 塊の数。kb は 8 の倍数にする
 std::vector<int> pos(n), rank(n), id(n), tag(kb), val(n + 8), sum(kc + 8);
 for(int k= 0; k < n; ++k) pos[k]= o[k].second, rank[pos[k]]= k, id[pos[k]]= k >> lb;
 std::vector<std::uint16_t> cnt(std::size_t(kc) * kb);
 for(int c= 1; c < kc; ++c) {
  std::uint16_t* const x= cnt.data() + std::size_t(c) * kb;
  std::copy(x - kb, x, x);
  for(int i= (c - 1) << lc; i < c << lc; ++i) ++x[id[i]];
 }
 // cnt の行と tag の積の和。1 つの積は n B 以下なので、n B が 32 bit に収まるときは、桁あふれしない回数ごとに 64 bit の和に移す。
 // 収まらないときは、積を 64 bit で求める。
 const auto dot= [&](const std::uint16_t* x) {
  long long s= 0;
  if(((long long)n << lb) <= 0xFFFFFFFFll) {
   const long long once= 0xFFFFFFFFll / ((long long)n << lb);
   for(int i= 0; i < kb;) {
    __m256i v= _mm256_setzero_si256();
    for(long long e= std::min<long long>(kb, i + 8 * once); i < e; i+= 8) v= _mm256_add_epi32(v, _mm256_mullo_epi32(_mm256_loadu_si256((const __m256i*)(tag.data() + i)), _mm256_cvtepu16_epi32(_mm_loadu_si128((const __m128i*)(x + i)))));
    s+= sum8(v);
   }
  } else {
   __m256i v= _mm256_setzero_si256();
   for(int i= 0; i < kb; i+= 8) {
    const __m256i t= _mm256_loadu_si256((const __m256i*)(tag.data() + i)), u= _mm256_cvtepu16_epi32(_mm_loadu_si128((const __m128i*)(x + i)));
    v= _mm256_add_epi64(v, _mm256_mul_epu32(t, u));
    v= _mm256_add_epi64(v, _mm256_mul_epu32(_mm256_srli_epi64(t, 32), _mm256_srli_epi64(u, 32)));
   }
   alignas(32) long long w[4];
   _mm256_store_si256((__m256i*)w, v);
   for(long long y: w) s+= y;
  }
  return s;
 };
 // c[0] から c[l - 1] の和。
 const auto prefix= [&](int l) {
  int c= l >> lc;
  long long s= 0;
  const auto part= [&](int x, int y) {
   long long t= 0;
   for(; x < y; ++x) t+= val[x] + tag[id[x]];
   return t;
  };
  if(const int e= std::min(n, (c + 1) << lc); l - (c << lc) > e - l && c + 1 < kc) s-= part(l, e), ++c;
  else s+= part(c << lc, l);
  __m256i v= _mm256_setzero_si256();
  int i= 0;
  for(; i + 8 <= c; i+= 8) v= _mm256_add_epi32(v, _mm256_loadu_si256((const __m256i*)(sum.data() + i)));
  alignas(32) int t[8];
  _mm256_store_si256((__m256i*)t, v);
  for(int y: t) s+= y;
  for(; i < c; ++i) s+= sum[i];
  return s + dot(cnt.data() + std::size_t(c) * kb);
 };
 std::vector<int> head(n + 2), by(q);
 for(const auto& [l, r]: qs) ++head[r + 1];
 for(int i= 0; i <= n; ++i) head[i + 1]+= head[i];
 {
  std::vector<int> at(head);
  for(int i= 0; i < q; ++i) by[at[qs[i].second]++]= i;
 }
 std::vector<long long> inv(n + 1);  // 接頭辞の転倒数
 for(int r= 0;; ++r) {
  for(int i= head[r]; i < head[r + 1]; ++i) {
   const long long l= qs[by[i]].first;
   if(l + 1 < r) ans[by[i]]= inv[r] - inv[l] - (prefix(int(l)) - l * (l - 1) / 2);
  }
  if(r == n) break;
  const int x= rank[r];
  int b= x >> lb;
  inv[r + 1]= inv[r] + r - (val[r] + tag[b]);
  const int e= std::min(n, (b + 1) << lb);
  if(e - x - 1 <= x - (b << lb)) {
   for(int k= x + 1; k < e; ++k) ++val[pos[k]], ++sum[pos[k] >> lc];
   ++b;
  } else
   for(int k= b << lb; k <= x; ++k) --val[pos[k]], --sum[pos[k] >> lc];
  for(; b & 7; ++b) ++tag[b];
  for(; b < kb; b+= 8) _mm256_storeu_si256((__m256i*)(tag.data() + b), _mm256_add_epi32(_mm256_loadu_si256((const __m256i*)(tag.data() + b)), _mm256_set1_epi32(1)));
 }
 return ans;
}
