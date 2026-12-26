#pragma once
#include <algorithm>
#include <bit>
#include <cassert>
#include <climits>
#include <cstddef>
#include <span>
#include <type_traits>
#include <vector>
#include "neo/base/core/util/argsort.hpp"
#include "neo/base/core/util/compress.hpp"
#include "neo/base/core/util/mmap_alloc.hpp"
#include "neo/base/core/util/simd.hpp"
// 静的な列の区間 [l, r) に、値 x が何回出てくるか。値ごとに出てくる位置を昇順に並べて 1 本につなぎ、x の位置の列の中で r 未満の数から
// l 未満の数を引く。値の番号は、値の範囲を最大 65536 個の区間に分けた表で狭めてから二分探索で引く。値と、その位置の列の始まりは並べて
// 置き、番号が決まれば読み足さずに済むようにする。32 回以上出てくる値は、位置の範囲も出てくる回数の 8 分の 1 ほどの区間に分けた表で狭める。
// 残りが 16 個以下になったら、AVX2 の比較で数える。どの値の表も位置の列と同じ順に、位置 8 つにつき 1 つの場所に置くので、始まりは覚えなくてよい。
template <class T= int> class RangeFrequency {
 static_assert(std::is_integral_v<T>, "RangeFrequency の値は整数");
 using U= std::make_unsigned_t<T>;
 template <class V> using Vec= std::vector<V, alloc_internal::MmapAllocNoInit<V, std::size_t(1) << 19>>;
 static constexpr int LONG= 32;  // この回数以上出てくる値は、位置の範囲の表を持つ
 struct Value {
  T x;
  int from;  // pos_ の中で x の位置が始まる所
 };
 int n_= 0, k_= 0, sh_= 0;  // k_ は値の種類の数
 Vec<Value> val_;           // 値の昇順。最後の 1 つは from だけを使う
 Vec<int> pos_;             // 後ろに 16 個の余りを置く
 Vec<int> cell_;
 std::vector<int> top_;     // top_[b] は、番号が b より小さい区間に入る値の数
 // c が真なら a、偽なら b。二分探索の向きは予測できないので、分岐にしない。
 template <class V> [[gnu::always_inline]] static V pick(bool c, V a, V b) {
#ifdef __clang__
  return __builtin_unpredictable(c) ? a : b;
#else
  return c ? a : b;
#endif
 }
 // x の番号。無ければ -1。
 [[gnu::always_inline]] int find(T x) const {
  if(!k_ || x < val_[0].x || val_[k_ - 1].x < x) return -1;
  const std::size_t b= std::size_t(U(U(x) - U(val_[0].x)) >> sh_);
  int i= top_[b], m= top_[b + 1] - i;
  if(!m) return -1;
  for(; m > 1; m-= m / 2) i= pick(!(x < val_[i + m / 2].x), i + m / 2, i);
  return val_[i].x == x ? i : -1;
 }
 // m 回 (LONG 以上) 出てくる値の位置を分ける幅は 2^shift(m)。分けた数に 1 を足しても m / 8 以下に収まる。
 [[gnu::always_inline]] int shift(int m) const { return std::max(0, int(std::bit_width(unsigned(n_))) + 1 - int(std::bit_width(unsigned(m / 8 - 1)))); }
 // 昇順の p[0], ..., p[m - 1] のうち v 未満のものの数。
 [[gnu::always_inline]] static int below(const int* p, int m, int v) {
  const int* a= p;
  for(; m > 16; m-= m / 2) a= pick(a[m / 2] < v, a + m / 2, a);
  const __m256i y= _mm256_set1_epi32(v);
  const unsigned lo= _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpgt_epi32(y, _mm256_loadu_si256((const __m256i*)a))));
  const unsigned hi= _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpgt_epi32(y, _mm256_loadu_si256((const __m256i*)(a + 8)))));
  return int(a - p) + std::popcount((lo | hi << 8) & ((1u << m) - 1));
 }
 void build_positions(std::vector<T>& a) {
  if constexpr(sizeof(T) == 4) {  // 値の順に並べた添字が、そのまま位置の列になる
   const std::vector<int> p= argsort(a);
   std::copy(p.begin(), p.end(), pos_.begin());
   val_.reserve(n_ + 1);
   for(int j= 0; j < n_; ++j)
    if(const T x= a[p[j]]; !j || val_.back().x != x) val_.push_back({x, j});
   k_= int(val_.size()), val_.push_back({T(), n_});
  } else {
   const std::vector<T> xs= compress(a);  // a は番号の列になる
   k_= int(xs.size()), val_.resize(k_ + 1);
   for(int i= 0; i < k_; ++i) val_[i]= {xs[i], 0};
   val_[k_]= {T(), 0};
   for(const T& i: a) ++val_[std::size_t(U(i)) + 1].from;
   for(int i= 1; i < k_; ++i) val_[i + 1].from+= val_[i].from;
   // 番号 i の位置を val_[i].from から順に置く。置き終えると from は次の番号の始まりになるので、1 つずらして戻す。
   for(int i= 0; i < n_; ++i) pos_[val_[std::size_t(U(a[i]))].from++]= i;
   for(int i= k_; i > 0; --i) val_[i].from= val_[i - 1].from;
   val_[0].from= 0;
  }
 }
public:
 RangeFrequency()= default;
 explicit RangeFrequency(std::vector<T> a): n_(int(a.size())) {
  if(!n_) return;
  pos_.resize(n_ + 16), std::fill(pos_.end() - 16, pos_.end(), INT_MAX);
  build_positions(a);
  const T lo= val_[0].x;
  const unsigned long long d= U(U(val_[k_ - 1].x) - U(lo));
  while((d >> sh_) >> 16) ++sh_;
  top_.resize(std::size_t(d >> sh_) + 2);
  for(int i= 0; i < k_; ++i) ++top_[std::size_t(U(U(val_[i].x) - U(lo)) >> sh_) + 1];
  for(std::size_t b= 1; b < top_.size(); ++b) top_[b]+= top_[b - 1];
  cell_.resize(n_ / 8 + 1);
  for(int i= 0; i < k_; ++i)
   if(const int s= val_[i].from, m= val_[i + 1].from - s; m >= LONG) {
    const int sh= shift(m), b= n_ >> sh;
    int *const c= cell_.data() + s / 8, j= 0;
    for(int t= 0; t <= b + 1; c[t++]= j)
     while(j < m && pos_[s + j] >> sh < t) ++j;
   }
 }
 int size() const { return n_; }
 // a[l], ..., a[r - 1] のうち x に等しいものの数。0 <= l <= r <= size()。
 [[gnu::always_inline]] int freq(int l, int r, T x) const {
  assert(0 <= l && l <= r && r <= n_);
  const int i= find(x);
  if(i < 0) return 0;
  const int s= val_[i].from, m= val_[i + 1].from - s;
  const int* const p= pos_.data() + s;
  if(m < LONG) return below(p, m, r) - below(p, m, l);
  const int *const c= cell_.data() + s / 8, sh= shift(m), u= l >> sh, v= r >> sh;
  return c[v] + below(p + c[v], c[v + 1] - c[v], r) - c[u] - below(p + c[u], c[u + 1] - c[u], l);
 }
 // x が出てくる位置の昇順の列。
 std::span<const int> positions(T x) const {
  const int i= find(x);
  if(i < 0) return {};
  return {pos_.data() + val_[i].from, std::size_t(val_[i + 1].from - val_[i].from)};
 }
};
