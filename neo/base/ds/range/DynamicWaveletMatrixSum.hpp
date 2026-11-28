#pragma once
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <limits>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/ds/range/DynamicBitVectorSum.hpp"
// 列に位置を指定して挿入・削除・値の変更ができる、重み付きの wavelet matrix。重みは値そのもの (T) で、
// 各段の 0/1 の列は dynamic_bit_vector_sum_internal::DynamicBitVectorSum<T> (256 bit の塊 + Fenwick) で持つ。
// 値の順序は DynamicWaveletMatrix と同じく L bit の順位に写す。返すのは、k 番目、x 未満・以下の個数、
// x 未満の重みの和、区間の重みの和、小さい方・大きい方から k 個の和、大きい方から食べて和が k 以上に
// なる最小個数。値は正で、和が T に収まる範囲で使う (yuki 925 は T = unsigned long long の L = 40、
// ABC 467 G は T = long long の L = 31)。
// 設計と書き比べの記録は algo-notes の notes/dynamic-wavelet-matrix-problems.md。
template <class T= int, int L= std::numeric_limits<T>::digits + (std::is_signed_v<T> ? 1 : 0)> class DynamicWaveletMatrixSum {
 using U= std::make_unsigned_t<T>;
 using W= T;
 int n= 0;
 dynamic_bit_vector_sum_internal::DynamicBitVectorSum<W> bv[L];
 int mid[L]= {};
 [[gnu::always_inline]] static U encode(T x) {
  U u= static_cast<U>(x);
  if constexpr(std::is_signed_v<T>) u^= U(1) << (L - 1);
  return u;
 }
 [[gnu::always_inline]] static T decode(U u) {
  if constexpr(std::is_signed_v<T>) {
   u^= U(1) << (L - 1);
   if constexpr(L < std::numeric_limits<U>::digits) {
    const U m= (U(1) << L) - 1;
    u&= m;
    if((u >> (L - 1)) & 1) u|= ~m;
   }
  }
  return static_cast<T>(u);
 }
 [[gnu::always_inline]] void insert_key(int k, U u, T w) {
  for(int h= L - 1; h >= 0; --h) {
   const bool b= (u >> h) & 1;
   const int o= bv[h].insert_rank(k, b, w);
   if(b) k= mid[h] + o;
   else k-= o, ++mid[h];
  }
  ++n;
 }
 [[gnu::always_inline]] U erase_key(int k) {
  U res= 0;
  for(int h= L - 1; h >= 0; --h) {
   const auto r= bv[h].erase_rank(k);
   if(r.bit) res|= U(1) << h, k= mid[h] + r.ones_before;
   else k-= r.ones_before, --mid[h];
  }
  --n;
  return res;
 }
 [[gnu::always_inline]] U access_key(int k) const {
  U res= 0;
  for(int h= L - 1; h >= 0; --h) {
   const auto [b, o]= bv[h].access_rank(k);
   if(b) res|= U(1) << h, k= mid[h] + o;
   else k-= o;
  }
  return res;
 }
 [[gnu::always_inline]] U kth_key(int l, int r, int k) const {
  U res= 0;
  for(int h= L - 1; h >= 0; --h) {
   const int ol= bv[h].rank1(l), orr= bv[h].rank1(r), z= (r - l) - (orr - ol);
   if(k < z) l-= ol, r-= orr;
   else k-= z, res|= U(1) << h, l= mid[h] + ol, r= mid[h] + orr;
  }
  return res;
 }
 [[gnu::always_inline]] int count_key_lt(int l, int r, U u) const {
  int c= 0;
  for(int h= L - 1; h >= 0; --h) {
   const int ol= bv[h].rank1(l), orr= bv[h].rank1(r);
   if((u >> h) & 1) c+= (r - l) - (orr - ol), l= mid[h] + ol, r= mid[h] + orr;
   else l-= ol, r-= orr;
  }
  return c;
 }
 [[gnu::always_inline]] int count_key(int l, int r, U u) const {
  for(int h= L - 1; h >= 0; --h) {
   const int ol= bv[h].rank1(l), orr= bv[h].rank1(r);
   if((u >> h) & 1) l= mid[h] + ol, r= mid[h] + orr;
   else l-= ol, r-= orr;
  }
  return r - l;
 }
 [[gnu::always_inline]] std::pair<int, W> count_sum_key_lt(int l, int r, U u) const {
  int c= 0;
  W s= W();
  for(int h= L - 1; h >= 0; --h) {
   const int ol= bv[h].rank1(l), orr= bv[h].rank1(r);
   if((u >> h) & 1) c+= (r - l) - (orr - ol), s+= bv[h].sum0(l, r), l= mid[h] + ol, r= mid[h] + orr;
   else l-= ol, r-= orr;
  }
  return {c, s};
 }
public:
 DynamicWaveletMatrixSum()= default;
 explicit DynamicWaveletMatrixSum(std::vector<T> a): n(a.size()) {
  std::vector<U> cur(n), nxt(n), zero(n), one(n);
  std::vector<T> val(n), nval(n), vzero(n), vone(n);
  for(int i= 0; i < n; ++i) cur[i]= encode(a[i]), val[i]= a[i];
  for(int h= L - 1; h >= 0; --h) {
   int z= 0, o= 0;
   for(int i= 0; i < n; ++i) {
    const bool b= (cur[i] >> h) & 1;
    bv[h].insert_rank(i, b, val[i]);
    if(b) one[o]= cur[i], vone[o++]= val[i];
    else zero[z]= cur[i], vzero[z++]= val[i];
   }
   mid[h]= z;
   for(int i= 0; i < z; ++i) nxt[i]= zero[i], nval[i]= vzero[i];
   for(int i= 0; i < o; ++i) nxt[z + i]= one[i], nval[z + i]= vone[i];
   cur.swap(nxt);
   val.swap(nval);
  }
 }
 int size() const { return n; }
 // 位置 k (0 <= k <= n) に、値と重みが同じ x を挿む。
 void insert(int k, T x) { insert_key(k, encode(x), x); }
 // 位置 k (0 <= k < n) を消し、消した値を返す。
 [[gnu::always_inline]] T erase(int k) { return decode(erase_key(k)); }
 // 位置 k の値を x にする。erase と insert を続けて行う。
 [[gnu::always_inline]] void set(int k, T x) { erase_key(k), insert_key(k, encode(x), x); }
 [[gnu::always_inline]] T access(int k) const { return decode(access_key(k)); }
 [[gnu::always_inline]] T operator[](int k) const { return access(k); }
 // [l, r) の小さい方から k 番目 (0 始まり)。0 <= k < r - l。
 [[gnu::always_inline]] T kth_smallest(int l, int r, int k) const { return decode(kth_key(l, r, k)); }
 // [l, r) の大きい方から k 番目 (0 始まり)。0 <= k < r - l。
 [[gnu::always_inline]] T kth_largest(int l, int r, int k) const { return kth_smallest(l, r, r - l - 1 - k); }
 // [l, r) のうち x 未満の個数。
 [[gnu::always_inline]] int count_lt(int l, int r, T x) const { return count_key_lt(l, r, encode(x)); }
 // [l, r) のうち x 以下の個数。
 [[gnu::always_inline]] int count_le(int l, int r, T x) const { return count_key_lt(l, r, encode(x)) + count_key(l, r, encode(x)); }
 // [l, r) のうち値が [lo, hi) に入る個数。lo >= hi なら 0。
 [[gnu::always_inline]] int count(int l, int r, T lo, T hi) const { return lo < hi ? count_lt(l, r, hi) - count_lt(l, r, lo) : 0; }
 // [l, r) のうちちょうど x の個数。
 [[gnu::always_inline]] int freq(int l, int r, T x) const { return count_key(l, r, encode(x)); }
 // [l, r) のうち x 未満の個数と重みの和。
 [[gnu::always_inline]] std::pair<int, W> count_sum_lt(int l, int r, T x) const { return count_sum_key_lt(l, r, encode(x)); }
 // [l, r) のうち x 以下の個数と重みの和。
 [[gnu::always_inline]] std::pair<int, W> count_sum_le(int l, int r, T x) const {
  auto [c, s]= count_sum_key_lt(l, r, encode(x));
  const int f= count_key(l, r, encode(x));
  return {c + f, s + W(x) * f};
 }
 // [l, r) のうち値が [lo, hi) に入る個数と重みの和。
 [[gnu::always_inline]] std::pair<int, W> count_sum(int l, int r, T lo, T hi) const {
  if(!(lo < hi)) return {0, W()};
  const auto a= count_sum_key_lt(l, r, encode(lo)), b= count_sum_key_lt(l, r, encode(hi));
  return {b.first - a.first, b.second - a.second};
 }
 // [l, r) の重みの和。
 [[gnu::always_inline]] W sum(int l, int r) const { return bv[L - 1].sum_all(l, r); }
 // [l, r) の小さい方から k 個の和。
 [[gnu::always_inline]] W sum_smallest(int l, int r, int k) const {
  if(k <= 0) return W();
  const T v= kth_smallest(l, r, k - 1);
  const auto [c, s]= count_sum_lt(l, r, v);
  return s + W(v) * (k - c);
 }
 // [l, r) の大きい方から k 個の和。
 [[gnu::always_inline]] W sum_largest(int l, int r, int k) const { return sum(l, r) - sum_smallest(l, r, r - l - k); }
 // [l, r) の大きい方から選んで和が k 以上になる最小個数。総和が k 未満なら -1。値は正とする。
 [[gnu::always_inline]] int min_count_ge(int l, int r, T k) const {
  if(sum(l, r) < k) return -1;
  int cnt= 0;
  U vk= 0;
  for(int h= L - 1; h >= 0; --h) {
   const int ol= bv[h].rank1(l), orr= bv[h].rank1(r), c1= orr - ol;
   const W s1= bv[h].sum1(l, r);
   if(s1 >= k) vk|= U(1) << h, l= mid[h] + ol, r= mid[h] + orr;
   else k-= s1, cnt+= c1, l-= ol, r-= orr;
  }
  if(k > 0) {
   const T v= decode(vk);
   if(v <= 0) return -1;
   cnt+= (int)((k + v - 1) / v);
  }
  return cnt;
 }
};
