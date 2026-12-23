#pragma once
#include <algorithm>
#include <bit>
#include <cassert>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/geo/Point.hpp"
#include "neo/base/core/nt/isqrt.hpp"
#include "neo/base/core/util/radix_sort.hpp"
#include "neo/base/core/util/rng.hpp"
// 最近点対。
// 整数の座標で幅と高さが 2^31 未満なら、乱数で選んだ n/4 組の最短距離 d を上限にして、高さが d より高い 2 の冪の帯に分けて掃く。期待 O(n)。
// どんな点の置き方でも、d の定数倍より近い組は期待値で O(n) 個なので、掃くときに見る組も O(n) で済む。
// それ以外 (浮動小数点数や広い座標) は、y の順に並べて分割統治し、統合のときに x の差が最短距離未満の点だけを見る。
namespace closest_pair_internal {
using u32= unsigned;
using u64= unsigned long long;
// 点は y を上 32 bit、x を下 32 bit に詰める。どちらも 2^31 未満。
[[gnu::always_inline]] inline u64 distance(u64 a, u64 b) {
 const long long dx= (long long)u32(a) - (long long)u32(b), dy= (long long)(a >> 32) - (long long)(b >> 32);
 return u64(dx * dx) + u64(dy * dy);
}
// p の中の最近点対。p は 2 個以上。xbit は x の bit 数。
inline std::pair<u64, u64> solve(std::vector<u64>& p, int xbit) {
 const u32 n= u32(p.size());
 u64 best= ~u64(0), a= p[0], b= p[1];
 const auto attempt= [&](u64 s, u64 t) {
  if(const u64 d= distance(s, t); d < best) best= d, a= s, b= t;
 };
 if(n <= 32) {
  for(u32 i= 1; i < n; ++i)
   for(u32 j= 0; j < i; ++j) attempt(p[i], p[j]);
  return {a, b};
 }
 attempt(p[0], p[1]);
 for(u32 k= n / 4; k; --k) {
  const u32 i= u32(rng(n));
  u32 j= u32(rng(n - 1));
  attempt(p[i], p[j + (j >= i)]);
 }
 if(!best) return {a, b};
 // 差が limit 以下の座標の組だけが、best を縮める。
 u64 limit= isqrt_internal::isqrt(best - 1);
 const int shift= std::bit_width(limit);  // 帯の高さ 2^shift は limit より大きいので、2 つ以上離れた帯の点は見なくてよい
 radix_sort(p, [shift, xbit](u64 v) { return (v >> (32 + shift)) << xbit | u32(v); });
 const auto look= [&](u64 s, u64 t) {
  if(const u64 d= distance(s, t); d < best) best= d, a= s, b= t, limit= d ? isqrt_internal::isqrt(d - 1) : 0;
 };
 u32 prev= 0, first= 0;  // [prev, first) は直前の帯
 while(first < n && best) {
  const u64 lane= p[first] >> (32 + shift);
  u32 end= first + 1;
  while(end < n && p[end] >> (32 + shift) == lane) ++end;
  const bool below= first && (p[first - 1] >> (32 + shift)) + 1 == lane;
  for(u32 i= first, left= prev; i < end; ++i) {
   const u64 s= p[i], x= u32(s);
   // 同じ帯の、x が小さい側
   for(u32 j= i; j > first && x - u32(p[j - 1]) <= limit; --j) look(s, p[j - 1]);
   // 直前の帯。帯の下の端から離れた点は届かない。
   if(!below || (s >> 32) - (lane << shift) >= limit) continue;
   while(left < first && u32(p[left]) + limit < x) ++left;
   for(u32 j= left; j < first && u32(p[j]) <= x + limit; ++j) look(s, p[j]);
  }
  prev= first, first= end;
 }
 return {a, b};
}
}
// 最近点対の 2 点を返す。ps は 2 点以上。
template <class K> std::pair<Point<K>, Point<K>> closest_pair(std::vector<Point<K>> ps) {
 int n= ps.size();
 assert(n >= 2);
 if constexpr(std::is_integral_v<K>) {
  K x0= ps[0].x, x1= x0, y0= ps[0].y, y1= y0;
  for(const auto& p: ps) x0= std::min(x0, p.x), x1= std::max(x1, p.x), y0= std::min(y0, p.y), y1= std::max(y1, p.y);
  if(wide_t<K>(x1) - x0 <= 0x7FFFFFFF && wide_t<K>(y1) - y0 <= 0x7FFFFFFF) {
   using u64= closest_pair_internal::u64;
   std::vector<u64> q(n);
   for(int i= 0; i < n; ++i) q[i]= u64(ps[i].y - y0) << 32 | u64(ps[i].x - x0);
   const auto [a, b]= closest_pair_internal::solve(q, std::bit_width(u64(x1 - x0)));
   const auto back= [&](u64 v) { return Point<K>(K(x0 + K(v & 0xFFFFFFFF)), K(y0 + K(v >> 32))); };
   return {back(a), back(b)};
  }
 }
 std::sort(ps.begin(), ps.end(), [](const Point<K>& p, const Point<K>& q) { return p.y < q.y; });
 std::vector<Point<K>> memo(n);
 std::pair<Point<K>, Point<K>> ret= {ps[0], ps[1]};
 auto best= dist2(ps[0], ps[1]);
 auto rec= [&](auto& rec, int l, int r) -> void {
  if(r - l == 1) return;
  int m= (l + r) / 2;
  using D= std::conditional_t<std::is_integral_v<K>, wide_t<K>, K>;  // 座標の差。整数は K をはみ出しうる
  const D y= ps[m].y;
  D d;
  wide_t<K> tmp;
  rec(rec, l, m), rec(rec, m, r), std::inplace_merge(ps.begin() + l, ps.begin() + m, ps.begin() + r);
  for(int i= l, cnt= 0; i < r; ++i) {
   if(d= D(ps[i].y) - y; wide_t<K>(d) * d >= best) continue;
   for(int j= cnt; j--;) {
    if(d= D(ps[i].x) - memo[j].x, tmp= wide_t<K>(d) * d; tmp >= best) break;
    if(d= D(ps[i].y) - memo[j].y, tmp+= wide_t<K>(d) * d; best > tmp) best= tmp, ret= {ps[i], memo[j]};
   }
   memo[cnt++]= ps[i];
  }
 };
 return rec(rec, 0, n), ret;
}
