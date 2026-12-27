#pragma once
#include "neo/base/core/util/simd.hpp"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <vector>
// 位置を指定して bit を挿し、消し、書き換えられる列。[0, k) の 1 の数を数える。W が void でなければ、bit ごとに重み W を持ち、[0, k) の
// 重みの和も返す。動的 wavelet matrix が各段の 0/1 の列に使う。
// 列を塊 (重みなしは 256 bit、重みつきは 128 bit まで) に切り、塊を 32 個までの組にまとめる。bit の数と 1 の数は、組の前までと、
// 組の中で塊の前までの累積で持つ。位置から塊を探すのは累積の配列を AVX2 で比べて数えるだけ、挿したあとの更新は後ろの欄に足すだけで、
// どちらも分岐しない。重みの和は組ごとと塊ごとに持ち、問い合わせのときに前の分を足す。塊が埋まったら半分ずつに割り、組の中で 1 つずらして入れる。組も埋まっていたら、組を作り直す (O(塊の数))。
// 書き比べの記録は algo-notes の notes/dynamic-wavelet-matrix-problems.md。
namespace dynamic_bit_vector_internal {
using u64= unsigned long long;
// x の下の t bit (0 <= t < 64)。
[[gnu::always_inline]] inline u64 low_bits(u64 x, int t) {
#ifdef __BMI2__
 return _bzhi_u64(x, unsigned(t));
#else
 return x & ~(~u64(0) << t);
#endif
}
// 256 bit の列。w[4] には、先頭から 64 i 個 (1 <= i <= 4) の 1 の数を、下から 12 i bit 目に詰めて持つ。
struct Bits {
 static constexpr u64 F= u64(1) << 12 | u64(1) << 24 | u64(1) << 36 | u64(1) << 48;
 u64 w[5];
 // 先頭から off 個 (0 <= off <= 256) の 1 の数。off = 256 では w[4] の下 0 bit を読む。
 [[gnu::always_inline]] int pop(int off) const {
  const int q= off >> 6;
  return int(w[4] >> (12 * q) & 4095) + __builtin_popcountll(low_bits(w[q], off & 63));
 }
 [[gnu::always_inline]] bool get(int off) const { return w[off >> 6] >> (off & 63) & 1; }
 void count() {
  int c= 0;
  w[4]= 0;
  for(int i= 0; i < 4; ++i) c+= __builtin_popcountll(w[i]), w[4]|= u64(c) << (12 * (i + 1));
 }
 // 語 i が off より前の bit、off の bit、後ろの bit のどれを持つかの印。
 [[gnu::always_inline]] static __m256i at(int off) { return _mm256_sub_epi64(_mm256_set1_epi64x(off), _mm256_setr_epi64x(0, 64, 128, 192)); }
 // off より前の 1 が並ぶ列。t は at(off)。
 [[gnu::always_inline]] static __m256i before(__m256i t) { return _mm256_andnot_si256(_mm256_sllv_epi64(_mm256_set1_epi64x(-1), _mm256_max_epi32(t, _mm256_setzero_si256())), _mm256_set1_epi64x(-1)); }
 // off の後ろを 1 つずらし、off に bit を入れる。最後の bit は 0 であること。
 [[gnu::always_inline]] void insert(int off, bool bit) {
  const __m256i x= _mm256_loadu_si256((const __m256i*)w), t= at(off), m= before(t), b= _mm256_sllv_epi64(_mm256_set1_epi64x(1), t);
  const __m256i c= _mm256_blend_epi32(_mm256_permute4x64_epi64(_mm256_srli_epi64(x, 63), 0b10010000), _mm256_setzero_si256(), 0b00000011);
  const __m256i y= _mm256_andnot_si256(_mm256_or_si256(m, b), _mm256_or_si256(_mm256_slli_epi64(x, 1), c));
  const u64 top= u64(unsigned(_mm256_movemask_pd(_mm256_castsi256_pd(x)))) * (u64(1) << 12 | u64(1) << 23 | u64(1) << 34 | u64(1) << 45) & F;  // 語をまたぐ bit
  _mm256_storeu_si256((__m256i*)w, _mm256_or_si256(_mm256_or_si256(_mm256_and_si256(x, m), y), _mm256_and_si256(b, _mm256_set1_epi64x(-(long long)bit))));
  const u64 k= ~u64(0) << (12 * (off >> 6) + 12);
  w[4]+= (-u64(bit) & F & k) - (top & k);
 }
 // off の bit を消し、後ろを 1 つ詰める。
 [[gnu::always_inline]] void erase(int off, bool bit) {
  const __m256i x= _mm256_loadu_si256((const __m256i*)w), m= before(at(off));
  const __m256i c= _mm256_blend_epi32(_mm256_permute4x64_epi64(_mm256_slli_epi64(x, 63), 0b00111001), _mm256_setzero_si256(), 0b11000000);
  const u64 low= u64(unsigned(_mm256_movemask_pd(_mm256_castsi256_pd(_mm256_slli_epi64(x, 63))))) * (u64(1) | u64(1) << 11 | u64(1) << 22 | u64(1) << 33) & F;
  _mm256_storeu_si256((__m256i*)w, _mm256_or_si256(_mm256_and_si256(x, m), _mm256_andnot_si256(m, _mm256_or_si256(_mm256_srli_epi64(x, 1), c))));
  const u64 k= ~u64(0) << (12 * (off >> 6) + 12);
  w[4]+= (low & k) - (-u64(bit) & F & k);
 }
 [[gnu::always_inline]] void flip(int off, bool bit) {
  const u64 d= F & ~u64(0) << (12 * (off >> 6) + 12);
  w[off >> 6]^= u64(1) << (off & 63), w[4]+= bit ? d : -d;
 }
};
// a[i] += x、b[i] += y (p < i < m)。m は 8 (short なら 16) の倍数で、どちらも m 個分ある。
[[gnu::always_inline]] inline void add_after(int* a, int* b, int m, int p, int x, int y) {
 const __m256i xx= _mm256_set1_epi32(x), yy= _mm256_set1_epi32(y), pp= _mm256_set1_epi32(p), eight= _mm256_set1_epi32(8);
 int i= (p + 1) & ~7;
 for(__m256i j= _mm256_add_epi32(_mm256_set1_epi32(i), _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7)); i < m; i+= 8, j= _mm256_add_epi32(j, eight)) {
  const __m256i k= _mm256_cmpgt_epi32(j, pp);
  _mm256_storeu_si256((__m256i*)(a + i), _mm256_add_epi32(_mm256_loadu_si256((const __m256i*)(a + i)), _mm256_and_si256(xx, k)));
  _mm256_storeu_si256((__m256i*)(b + i), _mm256_add_epi32(_mm256_loadu_si256((const __m256i*)(b + i)), _mm256_and_si256(yy, k)));
 }
}
template <int m> [[gnu::always_inline]] inline void add_after(short* a, short* b, int p, int x, int y) {
 const __m256i xx= _mm256_set1_epi16(short(x)), yy= _mm256_set1_epi16(short(y)), pp= _mm256_set1_epi16(short(p)), i0= _mm256_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
 for(int i= 0; i < m; i+= 16) {
  const __m256i k= _mm256_cmpgt_epi16(_mm256_add_epi16(i0, _mm256_set1_epi16(short(i))), pp);
  _mm256_storeu_si256((__m256i*)(a + i), _mm256_add_epi16(_mm256_loadu_si256((const __m256i*)(a + i)), _mm256_and_si256(xx, k)));
  _mm256_storeu_si256((__m256i*)(b + i), _mm256_add_epi16(_mm256_loadu_si256((const __m256i*)(b + i)), _mm256_and_si256(yy, k)));
 }
}
// v[0..m) のうち k より大きいものの数。
[[gnu::always_inline]] inline int count_gt(const int* v, int m, int k) {
 const __m256i kk= _mm256_set1_epi32(k);
 __m256i a= _mm256_setzero_si256();
 for(int i= 0; i < m; i+= 8) a= _mm256_sub_epi32(a, _mm256_cmpgt_epi32(_mm256_loadu_si256((const __m256i*)(v + i)), kk));
 __m128i h= _mm_add_epi32(_mm256_castsi256_si128(a), _mm256_extracti128_si256(a, 1));
 h= _mm_add_epi32(h, _mm_shuffle_epi32(h, 0x4e));
 return _mm_cvtsi128_si32(_mm_add_epi32(h, _mm_shuffle_epi32(h, 0xb1)));
}
[[gnu::always_inline]] inline int count_gt(const short* v, int m, int k) {
 const __m256i kk= _mm256_set1_epi16(short(k));
 int c= 0;
 for(int i= 0; i < m; i+= 16) c+= __builtin_popcount(unsigned(_mm256_movemask_epi8(_mm256_cmpgt_epi16(_mm256_loadu_si256((const __m256i*)(v + i)), kk))));
 return c >> 1;
}
// v[0] + ... + v[m - 1]。
template <class X> [[gnu::always_inline]] inline X total(const X* v, int m) {
 X r= X();
 int i= 0;
 if constexpr(std::is_integral_v<X> && sizeof(X) == 8) {
  __m256i a= _mm256_setzero_si256();
  for(; i + 4 <= m; i+= 4) a= _mm256_add_epi64(a, _mm256_loadu_si256((const __m256i*)(v + i)));
  const __m128i h= _mm_add_epi64(_mm256_castsi256_si128(a), _mm256_extracti128_si256(a, 1));
  r= X(_mm_cvtsi128_si64(h)) + X(_mm_cvtsi128_si64(_mm_unpackhi_epi64(h, h)));
 }
 for(; i < m; ++i) r+= v[i];
 return r;
}
template <class W, int CAP> struct Block: Bits {
 W ps[CAP / 64];  // ps[i] は、先頭から 64 i 個 (足りなければ全部) の重みの和
 W wt[CAP];
};
template <int CAP> struct Block<void, CAP>: Bits {};
template <class W= void> class DynamicBitVector {
 static constexpr bool S= !std::is_void_v<W>;
 using V= std::conditional_t<S, W, int>;
 static constexpr int WORDS= S ? 2 : 4, CAP= 64 * WORDS, G= 32, INF= 1 << 30, INFS= 20000;
 static constexpr int FILL= CAP / 4 * 3, GFILL= 22;  // 組み立てで塊に入れる bit の数と、組に入れる塊の数
 using B= Block<W, CAP>;
 // 組。j 番目の塊について、組の中でそれより前の bit の数 at と 1 の数 on、pool の番号 id、重みの和 sum。使わない欄の at は INFS。
 // 使わない欄にも足し引きするが、組に入る bit は 8192 個までなので、INFS は埋もれない。
 struct Group {
  short at[G], on[G];
  int id[G], n= 0;
  V sum[S ? G : 1];
 };
 std::vector<B> pool;
 std::vector<int> spare;  // 空いた塊の番号
 std::vector<Group> gr;
 std::vector<int> head;  // 組 g より前の bit の数 head[g] と 1 の数 head[gv + g]。gv は組の数を 8 の倍数に切り上げたもので、使わない欄の bit の数は INF
 std::vector<V> gsum;    // 組の重みの和
 int n= 0, ones= 0, gv= 0;
 bool one= true;  // 組が 1 つだけ。短い列では組を探さず、head も書かない
 struct Pos {
  int g, j, off;
 };
 struct Info {
  int id, len, ones;
  V sum;
 };
 // 位置 k (0 <= k <= n) のある塊と、塊の中の位置。塊の境目なら後ろの塊、k = n なら最後の塊の末尾。IN は k < n (位置が塊の中) の印。
 template <bool IN= false> [[gnu::always_inline]] Pos find(int k) const {
  int g= 0;
  if(!one) g= gv - 1 - count_gt(head.data(), gv, k), k-= head[g];
  const int j= G - 1 - count_gt(gr[g].at, G, k), off= k - gr[g].at[j];
  if(IN && off >= CAP) __builtin_unreachable();
  return {g, j, off};
 }
 [[gnu::always_inline]] int ahead(int g, int j) const { return head[gv + g] + gr[g].on[j]; }  // 塊より前の 1 の数
 [[gnu::always_inline]] int length(int g, int j) const {
  const Group& a= gr[g];
  return (j + 1 < a.n ? a.at[j + 1] : (g + 1 < int(gr.size()) ? head[g + 1] : n) - head[g]) - a.at[j];
 }
 // 塊の先頭から off 個の重みの和。
 [[gnu::always_inline]] static V part(const B& b, int off) {
  const int q= std::min(off >> 6, WORDS - 1);
  return b.ps[q] + total(b.wt + 64 * q, off - 64 * q);
 }
 // 塊に bit が dn 個、1 が d1 個、重みが dw 増えたことを、累積と和に書く。
 [[gnu::always_inline]] void add(int g, int j, int dn, int d1, V dw) {
  if(!one) add_after(head.data(), head.data() + gv, gv, g, dn, d1);
  add_after<G>(gr[g].at, gr[g].on, j, dn, d1);
  if constexpr(S) gsum[g]+= dw, gr[g].sum[j]+= dw;
  n+= dn, ones+= d1;
 }
 // 長さ 0 でない塊を並べた列 v から組を作る。
 void group(const std::vector<Info>& v) {
  const int m= int(v.size()), ng= (m + GFILL - 1) / GFILL;
  one= ng == 1, gv= (ng + 7) & ~7, gr.assign(ng, Group()), head.assign(2 * gv, 0), std::fill_n(head.begin(), gv, INF);
  if constexpr(S) gsum.assign(ng, V());
  n= ones= 0;
  for(int g= 0, i= 0; g < ng; ++g) {
   Group& a= gr[g];
   head[g]= n, head[gv + g]= ones, std::fill_n(a.at, G, short(INFS)), std::fill_n(a.on, G, short(0));
   for(; a.n < GFILL && i < m; ++i) {
    const int j= a.n++;
    a.at[j]= short(n - head[g]), a.on[j]= short(ones - head[gv + g]), a.id[j]= v[i].id;
    if constexpr(S) gsum[g]+= a.sum[j]= v[i].sum;
    n+= v[i].len, ones+= v[i].ones;
   }
  }
 }
 void regroup() {
  std::vector<Info> v;
  for(int g= 0, ng= int(gr.size()); g < ng; ++g)
   for(int j= 0; j < gr[g].n; ++j) {
    const int e= j + 1 < gr[g].n ? ahead(g, j + 1) : g + 1 < ng ? ahead(g + 1, 0) : ones;
    v.push_back({gr[g].id[j], length(g, j), e - ahead(g, j), V()});
    if constexpr(S) v.back().sum= gr[g].sum[j];
   }
  group(v);
 }
 // 組の中で、j 番目から後ろの塊を 1 つ後ろ (前) へずらす。
 static void shift(Group& a, int j, int d) {
  const auto mv= [&](auto* p) { std::memmove(p + j + d, p + j, (a.n - j) * sizeof(*p)); };
  mv(a.at), mv(a.on), mv(a.id);
  if constexpr(S) mv(a.sum);
  a.n+= d;
  if(d < 0) a.at[a.n]= INFS;
 }
 // 長さ len の塊の ps を作り直し、全部の和を返す。
 static V presum(B& b, int len) {
  V r= V();
  for(int q= 0; q < WORDS; ++q) b.ps[q]= r, r+= total(b.wt + 64 * q, std::clamp(len - 64 * q, 0, 64));
  return r;
 }
 // 埋まった塊を半分ずつに割る。組が埋まっていたら組を作り直すだけにする (呼び出し元が探し直してもう一度呼ぶ)。
 [[gnu::noinline]] void split(int g, int j) {
  Group& c= gr[g];
  if(c.n == G) return regroup();
  int t;
  if(spare.empty()) t= int(pool.size()), pool.emplace_back();
  else t= spare.back(), spare.pop_back();
  constexpr int HW= WORDS / 2, H= CAP / 2;
  B &a= pool[c.id[j]], &b= pool[t];
  const int o= a.pop(H);
  std::fill_n(b.w, 4, u64(0));
  for(int i= 0; i < HW; ++i) b.w[i]= a.w[HW + i], a.w[HW + i]= 0;
  a.count(), b.count(), shift(c, j + 1, 1);
  c.at[j + 1]= short(c.at[j] + H), c.on[j + 1]= short(c.on[j] + o), c.id[j + 1]= t;
  if constexpr(S) std::copy_n(a.wt + H, H, b.wt), c.sum[j]= presum(a, H), c.sum[j + 1]= presum(b, H);
 }
 // 短くなった塊を外すか、組の中の次の塊とまとめる。len は今の長さ。
 [[gnu::noinline]] void shrink(int g, int j, int len) {
  Group& c= gr[g];
  if(!len) {
   if(!n) return;
   spare.push_back(c.id[j]), shift(c, j + 1, -1);
   if(!c.n) regroup();
   return;
  }
  if(j + 1 == c.n) return;
  const int m= length(g, j + 1);
  if(len + m > FILL) return;
  B &a= pool[c.id[j]], &b= pool[c.id[j + 1]];
  const int q= len >> 6, sh= len & 63;
  for(int i= 0; q + i < WORDS; ++i) {
   a.w[q + i]|= b.w[i] << sh;
   if(sh && q + i + 1 < WORDS) a.w[q + i + 1]|= b.w[i] >> (64 - sh);
  }
  a.count();
  if constexpr(S) std::copy_n(b.wt, m, a.wt + len), c.sum[j]= presum(a, len + m);
  spare.push_back(c.id[j + 1]), shift(c, j + 2, -1);
 }
public:
 struct Old {
  bool bit;
  int ones;  // 前にある 1 の数
  V weight;
 };
 struct Prefix {
  int ones;
  V sum;
 };
 // 使う前に build を呼ぶこと。空の列は build(0, ...) で作る。
 // bit(i) と重み weight(i) (0 <= i < m) から組む。O(m)。
 template <class F, class H> void build(int m, const F& bit, const H& weight) {
  const int k= std::max(1, (m + FILL - 1) / FILL);
  pool.resize(k), spare.clear();
  std::vector<Info> v(k);
  for(int t= 0; t < k; ++t) {
   B& b= pool[t];
   const int lo= t * FILL, len= std::min(m - lo, FILL);
   Info x{t, len, 0, V()};
   for(int q= 0; q < WORDS; ++q) {
    if constexpr(S) b.ps[q]= x.sum;
    u64 w= 0;
    for(int i= 64 * q; i < std::min(len, 64 * q + 64); ++i) {
     w|= u64(bool(bit(lo + i))) << (i & 63);
     if constexpr(S) x.sum+= b.wt[i]= weight(lo + i);
    }
    b.w[q]= w, x.ones+= __builtin_popcountll(w);
   }
   for(int q= WORDS; q < 4; ++q) b.w[q]= 0;
   b.count(), v[t]= x;
  }
  group(v);
 }
 int size() const { return n; }
 // [0, k) の 1 の数。
 [[gnu::always_inline]] int rank1(int k) const {
  const auto [g, j, off]= find(k);
  return ahead(g, j) + pool[gr[g].id[j]].pop(off);
 }
 // [0, k) の 1 の数と重みの和。
 [[gnu::always_inline]] Prefix prefix(int k) const {
  const auto [g, j, off]= find(k);
  const B& b= pool[gr[g].id[j]];
  return {ahead(g, j) + b.pop(off), total(gsum.data(), g) + total(gr[g].sum, j) + part(b, off)};
 }
 // 位置 k の bit と、[0, k) の 1 の数と、重み。
 [[gnu::always_inline]] Old access(int k) const {
  const auto [g, j, off]= find<true>(k);
  const B& b= pool[gr[g].id[j]];
  Old r{b.get(off), ahead(g, j) + b.pop(off), V()};
  if constexpr(S) r.weight= b.wt[off];
  return r;
 }
 // 位置 k (0 <= k <= n) に挿し、[0, k) の 1 の数を返す。
 [[gnu::always_inline]] int insert(int k, bool bit, V w= V()) {
  auto [g, j, off]= find(k);
  int len= length(g, j);
  while(len == CAP) [[unlikely]] {
   split(g, j);
   const Pos p= find(k);
   g= p.g, j= p.j, off= p.off, len= length(g, j);
  }
  B& b= pool[gr[g].id[j]];
  const int o= ahead(g, j) + b.pop(off);
  static_cast<Bits&>(b).insert(off, bit);
  if constexpr(S) {
   for(int i= 1; i < WORDS; ++i)
    if(off < 64 * i) b.ps[i]+= w - (len >= 64 * i ? b.wt[64 * i - 1] : V());
   std::memmove(b.wt + off + 1, b.wt + off, (len - off) * sizeof(V)), b.wt[off]= w;
  }
  add(g, j, 1, bit, w);
  return o;
 }
 // 位置 k (0 <= k < n) を消し、消したものを返す。
 [[gnu::always_inline]] Old erase(int k) {
  const auto [g, j, off]= find<true>(k);
  const int len= length(g, j);
  B& b= pool[gr[g].id[j]];
  Old r{b.get(off), ahead(g, j) + b.pop(off), V()};
  static_cast<Bits&>(b).erase(off, r.bit);
  if constexpr(S) {
   r.weight= b.wt[off];
   for(int i= 1; i < WORDS; ++i)
    if(off < 64 * i) b.ps[i]+= (len > 64 * i ? b.wt[64 * i] : V()) - r.weight;
   std::memmove(b.wt + off, b.wt + off + 1, (len - off - 1) * sizeof(V));
  }
  add(g, j, -1, -int(r.bit), V() - r.weight);
  if(len - 1 < CAP / 4) [[unlikely]] shrink(g, j, len - 1);
  return r;
 }
 // 位置 k を書き換え、書き換える前のものを返す。
 [[gnu::always_inline]] Old replace(int k, bool bit, V w= V()) {
  const auto [g, j, off]= find<true>(k);
  B& b= pool[gr[g].id[j]];
  Old r{b.get(off), ahead(g, j) + b.pop(off), V()};
  if constexpr(S) {
   r.weight= b.wt[off], b.wt[off]= w;
   for(int i= 1; i < WORDS; ++i)
    if(off < 64 * i) b.ps[i]+= w - r.weight;
   gsum[g]+= w - r.weight, gr[g].sum[j]+= w - r.weight;
  }
  if(bit != r.bit) {
   const int d= bit ? 1 : -1;
   b.flip(off, bit), ones+= d;
   if(!one) add_after(head.data() + gv, head.data() + gv, gv, g, d, 0);
   add_after<G>(gr[g].on, gr[g].on, j, d, 0);
  }
  return r;
 }
};
}  // namespace dynamic_bit_vector_internal
