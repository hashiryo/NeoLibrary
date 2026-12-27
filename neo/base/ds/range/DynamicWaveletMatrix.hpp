#pragma once
#include <array>
#include <cassert>
#include <limits>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/ds/range/DynamicBitVector.hpp"
// 列に位置を指定して挿入・削除・値の変更ができる wavelet matrix。区間の k 番目、値の範囲に入る個数、前後の値を答える。
// SUM が真なら (DynamicWaveletMatrixSum)、区間の中の x 未満の和、小さい方・大きい方から k 個の和なども答える。
// 各段の 0/1 の列は dynamic_bit_vector_internal::DynamicBitVector で持つ。値は T の順序を保つように L bit の符号なしの順位に写す
// (符号付きは最上位を反転する。値は L bit に収まること)。
// set は、新旧の値の上の bit が同じ段ではその場で書き換え、初めて違った段から下だけ、消す・挿すを行う。
// SUM では、各段に値そのものを重みとして持たせ、並べ替えたあとの列 (bv[0]) にも持たせる。段 h の区間 [l, r) のうち 0 の側の和は、
// 段 h の [l, r) の和から、次の段の 1 の側の区間の和を引いて求める。
// 設計と書き比べの記録は algo-notes の notes/dynamic-wavelet-matrix-problems.md。
template <class T= int, int L= std::numeric_limits<T>::digits + (std::is_signed_v<T> ? 1 : 0), bool SUM= false> class DynamicWaveletMatrix {
 using U= std::make_unsigned_t<T>;
 using BV= dynamic_bit_vector_internal::DynamicBitVector<std::conditional_t<SUM, T, void>>;
 int n= 0;
 std::array<BV, L + SUM> bv;  // 段 h は bv[h + SUM]
 std::array<int, L> mid{};    // 段 h の 0 の数
 [[gnu::always_inline]] BV& at(int h) { return bv[h + SUM]; }
 [[gnu::always_inline]] const BV& at(int h) const { return bv[h + SUM]; }
 [[gnu::always_inline]] static U encode(T x) {
  U u= static_cast<U>(x);
  if constexpr(std::is_signed_v<T>) {
   u^= U(1) << (L - 1);
   if constexpr(L < std::numeric_limits<U>::digits) u&= (U(1) << L) - 1;
  }
  return u;
 }
 [[gnu::always_inline]] static T decode(U u) {
  if constexpr(std::is_signed_v<T>) {
   u^= U(1) << (L - 1);
   if constexpr(L < std::numeric_limits<U>::digits)
    if((u >> (L - 1)) & 1) u|= ~((U(1) << L) - 1);
  }
  return static_cast<T>(u);
 }
 // 段 h の位置 k の値 x (bit は b) を挿し、次の段の位置を返す。
 [[gnu::always_inline]] int put(int h, int k, bool b, [[maybe_unused]] T x) {
  int o;
  if constexpr(SUM) o= at(h).insert(k, b, x);
  else o= at(h).insert(k, b);
  return b ? mid[h] + o : (++mid[h], k - o);
 }
 // 段 h の位置 k を消し、次の段の位置を返す。b に消した bit を書く。
 [[gnu::always_inline]] int take(int h, int k, bool& b) {
  const auto r= at(h).erase(k);
  return (b= r.bit) ? mid[h] + r.ones : (--mid[h], k - r.ones);
 }
 struct Range {
  int l, r;
 };
 // 段 h の区間 q を、bit が b の側へ写す。c に 0 の数を書く。
 [[gnu::always_inline]] Range down(int h, Range q, int& z, bool b) const {
  const int a= at(h).rank1(q.l), c= at(h).rank1(q.r);
  z= (q.r - q.l) - (c - a);
  return b ? Range{mid[h] + a, mid[h] + c} : Range{q.l - a, q.r - c};
 }
 // [l, r) のうち、順位が u 未満の個数と、ちょうど u の個数。
 [[gnu::always_inline]] std::pair<int, int> count_key(int l, int r, U u) const {
  int c= 0;
  Range q{l, r};
  for(int h= L - 1; h >= 0; --h) {
   int z;
   const bool b= (u >> h) & 1;
   q= down(h, q, z, b), c+= b ? z : 0;
  }
  return {c, q.r - q.l};
 }
 struct Part {
  int lt, eq;
  T sum;
 };
 // count_key に、u 未満の値の和を付けたもの。
 [[gnu::always_inline]] Part sum_key(int l, int r, U u) const {
  int c= 0;
  T s= T(), prev= T();
  bool b= false;
  for(int h= L - 1; h >= 0; --h) {
   const auto p= at(h).prefix(l), q= at(h).prefix(r);
   const T now= q.sum - p.sum;
   if(b) s+= prev - now;
   prev= now, b= (u >> h) & 1;
   if(b) c+= (r - l) - (q.ones - p.ones), l= mid[h] + p.ones, r= mid[h] + q.ones;
   else l-= p.ones, r-= q.ones;
  }
  if(b) s+= prev - (bv[0].prefix(r).sum - bv[0].prefix(l).sum);
  return {c, r - l, s};
 }
public:
 DynamicWaveletMatrix(): DynamicWaveletMatrix(std::vector<T>()) {}
 explicit DynamicWaveletMatrix(const std::vector<T>& a): n(int(a.size())) {
  std::vector<U> cur(n), nxt(n);
  for(int i= 0; i < n; ++i) cur[i]= encode(a[i]);
  const auto val= [&](int i) { return decode(cur[i]); };
  for(int h= L - 1; h >= 0; --h) {
   at(h).build(n, [&](int i) { return (cur[i] >> h) & 1; }, val);
   int p= 0, q= mid[h]= n - at(h).rank1(n);
   for(int i= 0; i < n; ++i) {
    const bool b= (cur[i] >> h) & 1;
    nxt[b ? q : p]= cur[i], p+= !b, q+= b;
   }
   cur.swap(nxt);
  }
  if constexpr(SUM) bv[0].build(n, [](int) { return false; }, val);
 }
 int size() const { return n; }
 // 位置 k (0 <= k <= n) の前に x を挿む。
 void insert(int k, T x) {
  assert(0 <= k && k <= n);
  const U u= encode(x);
  for(int h= L - 1; h >= 0; --h) k= put(h, k, (u >> h) & 1, x);
  if constexpr(SUM) bv[0].insert(k, false, x);
  ++n;
 }
 // 位置 k (0 <= k < n) を消し、消した値を返す。
 T erase(int k) {
  assert(0 <= k && k < n);
  U u= 0;
  for(int h= L - 1; h >= 0; --h) {
   bool b;
   k= take(h, k, b), u|= U(b) << h;
  }
  if constexpr(SUM) bv[0].erase(k);
  --n;
  return decode(u);
 }
 // 位置 k の値を x にする。
 void set(int k, T x) {
  assert(0 <= k && k < n);
  const U u= encode(x);
  for(int h= L - 1; h >= 0; --h) {
   const bool b= (u >> h) & 1;
   dynamic_bit_vector_internal::DynamicBitVector<std::conditional_t<SUM, T, void>>& v= at(h);
   typename BV::Old r;
   if constexpr(SUM) r= v.replace(k, b, x);
   else r= v.replace(k, b);
   if(r.bit == b) {
    k= b ? mid[h] + r.ones : k - r.ones;
    continue;
   }
   int e= r.bit ? mid[h] + r.ones : k - r.ones;  // 前の値の位置
   mid[h]+= b ? -1 : 1, k= b ? mid[h] + r.ones : k - r.ones;
   while(h--) {
    bool c;
    e= take(h, e, c), k= put(h, k, (u >> h) & 1, x);
   }
   if constexpr(SUM) bv[0].erase(e), bv[0].insert(k, false, x);
   return;
  }
  if constexpr(SUM) bv[0].replace(k, false, x);
 }
 T access(int k) const {
  U u= 0;
  for(int h= L - 1; h >= 0; --h) {
   const auto r= at(h).access(k);
   if constexpr(SUM) return r.weight;
   if(r.bit) u|= U(1) << h, k= mid[h] + r.ones;
   else k-= r.ones;
  }
  return decode(u);
 }
 T operator[](int k) const { return access(k); }
 // [l, r) の小さい方から k 番目 (0 始まり)。0 <= k < r - l。
 T kth_smallest(int l, int r, int k) const {
  U u= 0;
  for(int h= L - 1; h >= 0; --h) {
   const int a= at(h).rank1(l), c= at(h).rank1(r), z= (r - l) - (c - a);
   if(k < z) l-= a, r-= c;
   else k-= z, u|= U(1) << h, l= mid[h] + a, r= mid[h] + c;
  }
  return decode(u);
 }
 // [l, r) の大きい方から k 番目 (0 始まり)。0 <= k < r - l。
 T kth_largest(int l, int r, int k) const { return kth_smallest(l, r, r - l - 1 - k); }
 // [l, r) のうち x 未満の個数。
 int count_lt(int l, int r, T x) const { return count_key(l, r, encode(x)).first; }
 // [l, r) のうち x 以下の個数。
 int count_le(int l, int r, T x) const {
  const auto [c, e]= count_key(l, r, encode(x));
  return c + e;
 }
 // [l, r) のうち値が [lo, hi) に入る個数。lo >= hi なら 0。
 int count(int l, int r, T lo, T hi) const { return lo < hi ? count_lt(l, r, hi) - count_lt(l, r, lo) : 0; }
 // [l, r) のうちちょうど x の個数。
 int freq(int l, int r, T x) const { return count_key(l, r, encode(x)).second; }
 // [l, r) のうち x 未満の最大。無ければ nullopt。
 std::optional<T> max_lt(int l, int r, T x) const {
  const int c= count_lt(l, r, x);
  return c ? std::optional<T>(kth_smallest(l, r, c - 1)) : std::nullopt;
 }
 // [l, r) のうち x 以下の最大。無ければ nullopt。
 std::optional<T> max_le(int l, int r, T x) const {
  const int c= count_le(l, r, x);
  return c ? std::optional<T>(kth_smallest(l, r, c - 1)) : std::nullopt;
 }
 // [l, r) のうち x 以上の最小。無ければ nullopt。
 std::optional<T> min_ge(int l, int r, T x) const {
  const int c= count_lt(l, r, x);
  return c < r - l ? std::optional<T>(kth_smallest(l, r, c)) : std::nullopt;
 }
 // [l, r) のうち x より大きい最小。無ければ nullopt。
 std::optional<T> min_gt(int l, int r, T x) const {
  const int c= count_le(l, r, x);
  return c < r - l ? std::optional<T>(kth_smallest(l, r, c)) : std::nullopt;
 }
 // ここから下は SUM のときだけ。和は T に収まる範囲で使う。
 // [l, r) の和。
 T sum(int l, int r) const requires SUM { return at(L - 1).prefix(r).sum - at(L - 1).prefix(l).sum; }
 // [l, r) のうち x 未満の個数と和。
 std::pair<int, T> count_sum_lt(int l, int r, T x) const requires SUM {
  const Part p= sum_key(l, r, encode(x));
  return {p.lt, p.sum};
 }
 // [l, r) のうち x 以下の個数と和。
 std::pair<int, T> count_sum_le(int l, int r, T x) const requires SUM {
  const Part p= sum_key(l, r, encode(x));
  return {p.lt + p.eq, p.sum + x * T(p.eq)};
 }
 // [l, r) のうち値が [lo, hi) に入る個数と和。
 std::pair<int, T> count_sum(int l, int r, T lo, T hi) const requires SUM {
  if(!(lo < hi)) return {0, T()};
  const Part a= sum_key(l, r, encode(lo)), b= sum_key(l, r, encode(hi));
  return {b.lt - a.lt, b.sum - a.sum};
 }
 // [l, r) の小さい方から k 個の和。
 T sum_smallest(int l, int r, int k) const requires SUM {
  if(k <= 0) return T();
  T s= T(), prev= T();
  U u= 0;
  bool b= false;
  for(int h= L - 1; h >= 0; --h) {
   const auto p= at(h).prefix(l), q= at(h).prefix(r);
   const T now= q.sum - p.sum;
   const int z= (r - l) - (q.ones - p.ones);
   if(b) s+= prev - now;
   prev= now, b= k >= z;
   if(b) k-= z, u|= U(1) << h, l= mid[h] + p.ones, r= mid[h] + q.ones;
   else l-= p.ones, r-= q.ones;
  }
  if(b) s+= prev - (bv[0].prefix(r).sum - bv[0].prefix(l).sum);
  return s + decode(u) * T(k);
 }
 // [l, r) の大きい方から k 個の和。
 T sum_largest(int l, int r, int k) const requires SUM { return sum(l, r) - sum_smallest(l, r, r - l - k); }
 // [l, r) の大きい方から選んで和が k 以上になる最小の個数。全部の和が k 未満なら -1。値は正とする。
 int min_count_ge(int l, int r, T k) const requires SUM {
  auto p= at(L - 1).prefix(l), q= at(L - 1).prefix(r);
  if(q.sum - p.sum < k) return -1;
  int c= 0;
  U u= 0;
  for(int h= L - 1; h >= 0; --h) {  // p と q は段 h の l と r のもの
   const int a= mid[h] + p.ones, b= mid[h] + q.ones;
   const auto x= bv[h + SUM - 1].prefix(a), y= bv[h + SUM - 1].prefix(b);
   if(y.sum - x.sum >= k) u|= U(1) << h, l= a, r= b, p= x, q= y;
   else {
    k-= y.sum - x.sum, c+= b - a, l-= p.ones, r-= q.ones;
    if(h) p= at(h - 1).prefix(l), q= at(h - 1).prefix(r);
   }
  }
  if(k <= T()) return c;
  const T v= decode(u);
  return v <= T() ? -1 : c + int((k + v - 1) / v);
 }
};
template <class T= int, int L= std::numeric_limits<T>::digits + (std::is_signed_v<T> ? 1 : 0)> using DynamicWaveletMatrixSum= DynamicWaveletMatrix<T, L, true>;
