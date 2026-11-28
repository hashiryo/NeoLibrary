#pragma once
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <limits>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/ds/range/DynamicBitVector.hpp"
// 列に位置を指定して挿入・削除・値の変更ができる wavelet matrix。各段の 0/1 の列は
// dynamic_bit_vector_internal::DynamicBitVector (256 bit の塊 + Fenwick) で持つ。値は T の順序を保つように
// L bit の符号なしの順位に写す (符号付きは最上位の bit を反転する)。T が符号付きなら、値は
// -2^(L-1) 以上 2^(L-1) 未満、符号なしなら 0 以上 2^L 未満でなければならない。
// 返すのは、値の小さい方から k 番目、x 未満と x 以下の個数、[lo, hi) の個数、ちょうど x の個数、
// x 未満の最大と x 以上の最小。位置の挿入・削除・変更は O(L log N)、問いも O(L log N)。
// 挿入・削除の実装は procon-judge の self-dwm-insert-kth などで書き比べた (記録は algo-notes の
// notes/dynamic-wavelet-matrix-problems.md)。
template <class T= int, int L= std::numeric_limits<T>::digits + (std::is_signed_v<T> ? 1 : 0)> class DynamicWaveletMatrix {
 using U= std::make_unsigned_t<T>;
 int n= 0;
 dynamic_bit_vector_internal::DynamicBitVector bv[L];
 int mid[L]= {};  // 段 h の 0 の数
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
 [[gnu::always_inline]] void insert_key(int k, U u) {
  for(int h= L - 1; h >= 0; --h) {
   const bool b= (u >> h) & 1;
   const int o= bv[h].insert_rank(k, b);
   if(b) k= mid[h] + o;
   else k-= o, ++mid[h];
  }
  ++n;
 }
 [[gnu::always_inline]] U erase_key(int k) {
  U res= 0;
  for(int h= L - 1; h >= 0; --h) {
   const auto [b, o]= bv[h].erase_rank(k);
   if(b) res|= U(1) << h, k= mid[h] + o;
   else k-= o, --mid[h];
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
public:
 DynamicWaveletMatrix()= default;
 explicit DynamicWaveletMatrix(std::vector<T> a): n(a.size()) {
  std::vector<U> cur(n), nxt(n), zero(n), one(n);
  for(int i= 0; i < n; ++i) cur[i]= encode(a[i]);
  for(int h= L - 1; h >= 0; --h) {
   int z= 0, o= 0;
   for(int i= 0; i < n; ++i) {
    const bool b= (cur[i] >> h) & 1;
    bv[h].insert_rank(i, b);
    if(b) one[o++]= cur[i];
    else zero[z++]= cur[i];
   }
   mid[h]= z;
   for(int i= 0; i < z; ++i) nxt[i]= zero[i];
   for(int i= 0; i < o; ++i) nxt[z + i]= one[i];
   cur.swap(nxt);
  }
 }
 int size() const { return n; }
 // 位置 k (0 <= k <= n) に x を挿む。
 void insert(int k, T x) { insert_key(k, encode(x)); }
 // 位置 k (0 <= k < n) を消し、消した値を返す。
 [[gnu::always_inline]] T erase(int k) { return decode(erase_key(k)); }
 // 位置 k の値を x にする。erase と insert を続けて行う。
 [[gnu::always_inline]] void set(int k, T x) { erase_key(k), insert_key(k, encode(x)); }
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
 // [l, r) のうち x 未満の最大。無ければ nullopt。
 [[gnu::always_inline]] std::optional<T> max_lt(int l, int r, T x) const {
  const int c= count_lt(l, r, x);
  return c ? std::optional<T>(kth_smallest(l, r, c - 1)) : std::nullopt;
 }
 // [l, r) のうち x 以下の最大。無ければ nullopt。
 [[gnu::always_inline]] std::optional<T> max_le(int l, int r, T x) const {
  const int c= count_le(l, r, x);
  return c ? std::optional<T>(kth_smallest(l, r, c - 1)) : std::nullopt;
 }
 // [l, r) のうち x 以上の最小。無ければ nullopt。
 [[gnu::always_inline]] std::optional<T> min_ge(int l, int r, T x) const {
  const int c= count_lt(l, r, x);
  return c < r - l ? std::optional<T>(kth_smallest(l, r, c)) : std::nullopt;
 }
 // [l, r) のうち x より大きい最小。無ければ nullopt。
 [[gnu::always_inline]] std::optional<T> min_gt(int l, int r, T x) const {
  const int c= count_le(l, r, x);
  return c < r - l ? std::optional<T>(kth_smallest(l, r, c)) : std::nullopt;
 }
};
