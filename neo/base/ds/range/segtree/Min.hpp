#pragma once
#include <bit>
#include <limits>
#include "neo/base/ds/range/SegmentTree.hpp"
#include "neo/base/core/util/predicate.hpp"
#include "neo/base/core/util/simd.hpp"
// 最小のモノイド monoid::Min<T> と最大のモノイド monoid::Max<T>。SegmentTree<monoid::Min<T>> は、T が 64 bit 以下の
// 符号付き整数なら、子を 16 個持つ木になる。段 0 は要素を 16 個ずつの塊に並べ、段 h >= 1 の塊は子 16 個ぶんの最小を
// 並べて持つ (monoid::AddMin の木から加算の量を除いた形)。1 点の代入は葉を書き換え、段ごとに子の塊の 16 個の最小を
// AVX2 で取り直し、親の値が変わらなくなった段で止める。1 レーンの書き込みも、そのレーンを含む 32 byte をベクトルで読んで混ぜて
// 書く (あとのベクトルの読み込みが書き込みから値を受け取れるように)。mul (a[i] = min(a[i], x)) は値が小さくなる向きにしか動かない
// ので、子を読み直さずに上へ min を取るだけで済ます。区間の最小は、根から l と r - 1 が同じ子にある間は下り、
// 分かれたら左右の道を下りて、全部掛かるレーンの最小を比べる。T が 32 bit 以下なら値を i32 で持ち、16 個の塊が 64 byte
// (キャッシュの 1 行) に収まり、2 本の __m256i で扱う。64 bit なら i64 で持ち、4 本で扱う (gcc が __m256i の配列をスタックへ
// 退避するので、マスクは別々の変数で作る)。要素の無いレーンは、最小なら持つ型の最大、最大なら最小。それ以外の T は
// 二分木の汎用の形になる。max_right と min_left には、形の決まった述語 Ge (最小) と Le (最大) も渡せて、段ごとに
// 16 個の子を AVX2 の 1 回の比較と movemask で見て、述語を外れる子へ下りる速い道になる。述語の値の型は、木の値の
// 型に収まる符号付き整数 (木が long long なら Ge<long long> か Ge<int>) を受け、それ以外は組めない。
namespace monoid {
template <class V> struct Min {
 using T= V;
 using commute= void;
 using idempotent= void;
 static constexpr T ti() { return std::numeric_limits<V>::max(); }
 static constexpr T op(T a, T b) { return b < a ? b : a; }
};
template <class V> struct Max {
 using T= V;
 using commute= void;
 using idempotent= void;
 static constexpr T ti() { return std::numeric_limits<V>::lowest(); }
 static constexpr T op(T a, T b) { return a < b ? b : a; }
};
}
namespace segtree_min_internal {
using i64= long long;
using i32= int;
// 塊 (16 レーン) の操作を、持つ型 W (i64 か i32) で分ける。p は塊の先頭 (32 byte 境界)。
template <class W, bool MAX> struct Lanes {
 static constexpr W PAD= MAX ? std::numeric_limits<W>::min() : std::numeric_limits<W>::max();
 static __m256i ld(const W* p) { return _mm256_load_si256((const __m256i*)p); }
 static __m256i vbest(__m256i a, __m256i b) {
  if constexpr(sizeof(W) == 4) return MAX ? _mm256_max_epi32(a, b) : _mm256_min_epi32(a, b);
  else if constexpr(MAX) return _mm256_blendv_epi8(a, b, _mm256_cmpgt_epi64(b, a));
  else return _mm256_blendv_epi8(a, b, _mm256_cmpgt_epi64(a, b));
 }
 // 1 本の __m256i の中の最小。
 static W hbest1(__m256i m) {
  __m128i c= _mm256_castsi256_si128(m);
  const __m128i h= _mm256_extracti128_si256(m, 1);
  if constexpr(sizeof(W) == 4) {
   c= MAX ? _mm_max_epi32(c, h) : _mm_min_epi32(c, h);
   const __m128i s= _mm_shuffle_epi32(c, 0x4e);
   c= MAX ? _mm_max_epi32(c, s) : _mm_min_epi32(c, s);
   const __m128i t= _mm_shuffle_epi32(c, 0xb1);
   c= MAX ? _mm_max_epi32(c, t) : _mm_min_epi32(c, t);
   return _mm_cvtsi128_si32(c);
  } else {
   c= MAX ? _mm_blendv_epi8(c, h, _mm_cmpgt_epi64(h, c)) : _mm_blendv_epi8(c, h, _mm_cmpgt_epi64(c, h));
   const __m128i s= _mm_unpackhi_epi64(c, c);
   c= MAX ? _mm_blendv_epi8(c, s, _mm_cmpgt_epi64(s, c)) : _mm_blendv_epi8(c, s, _mm_cmpgt_epi64(c, s));
   return _mm_cvtsi128_si64(c);
  }
 }
 static W block(const W* p) {
  if constexpr(sizeof(W) == 4) return hbest1(vbest(ld(p), ld(p + 8)));
  else return hbest1(vbest(vbest(ld(p), ld(p + 4)), vbest(ld(p + 8), ld(p + 12))));
 }
 // レーン [lo, hi) の最小 (塊の外のレーンは PAD とみなす)。gcc は __m256i の配列をスタックへ退避するので別々の変数で作る。
 static W lanes(const W* p, int lo, int hi) {
  if constexpr(sizeof(W) == 4) {
   const __m256i pad= _mm256_set1_epi32(PAD);
   const __m256i L= _mm256_set1_epi32(lo - 1), R= _mm256_set1_epi32(hi);
   const __m256i i0= _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7), i1= _mm256_setr_epi32(8, 9, 10, 11, 12, 13, 14, 15);
   const __m256i k0= _mm256_and_si256(_mm256_cmpgt_epi32(i0, L), _mm256_cmpgt_epi32(R, i0));
   const __m256i k1= _mm256_and_si256(_mm256_cmpgt_epi32(i1, L), _mm256_cmpgt_epi32(R, i1));
   return hbest1(vbest(_mm256_blendv_epi8(pad, ld(p), k0), _mm256_blendv_epi8(pad, ld(p + 8), k1)));
  } else {
   const __m256i pad= _mm256_set1_epi64x(PAD);
   const __m256i L= _mm256_set1_epi64x(lo - 1), R= _mm256_set1_epi64x(hi);
   const __m256i i0= _mm256_setr_epi64x(0, 1, 2, 3), i1= _mm256_setr_epi64x(4, 5, 6, 7);
   const __m256i i2= _mm256_setr_epi64x(8, 9, 10, 11), i3= _mm256_setr_epi64x(12, 13, 14, 15);
   const __m256i k0= _mm256_and_si256(_mm256_cmpgt_epi64(i0, L), _mm256_cmpgt_epi64(R, i0));
   const __m256i k1= _mm256_and_si256(_mm256_cmpgt_epi64(i1, L), _mm256_cmpgt_epi64(R, i1));
   const __m256i k2= _mm256_and_si256(_mm256_cmpgt_epi64(i2, L), _mm256_cmpgt_epi64(R, i2));
   const __m256i k3= _mm256_and_si256(_mm256_cmpgt_epi64(i3, L), _mm256_cmpgt_epi64(R, i3));
   const __m256i a= vbest(_mm256_blendv_epi8(pad, ld(p), k0), _mm256_blendv_epi8(pad, ld(p + 4), k1));
   return hbest1(vbest(a, vbest(_mm256_blendv_epi8(pad, ld(p + 8), k2), _mm256_blendv_epi8(pad, ld(p + 12), k3))));
  }
 }
 // j 番目のレーンを v にする。スカラーで書くと、あとで同じ塊をベクトルで読むときに書き込みから値を受け取れず、
 // 書き込みが終わるまで待つ。ベクトルで読んで混ぜて書けば受け取れる。
 static void put(W* p, int j, W v) {
  if constexpr(sizeof(W) == 4) {
   __m256i* q= (__m256i*)(p + (j & ~7));
   const __m256i k= _mm256_cmpeq_epi32(_mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7), _mm256_set1_epi32(j & 7));
   _mm256_store_si256(q, _mm256_blendv_epi8(_mm256_load_si256(q), _mm256_set1_epi32(v), k));
  } else {
   __m256i* q= (__m256i*)(p + (j & ~3));
   const __m256i k= _mm256_cmpeq_epi64(_mm256_setr_epi64x(0, 1, 2, 3), _mm256_set1_epi64x(j & 3));
   _mm256_store_si256(q, _mm256_blendv_epi8(_mm256_load_si256(q), _mm256_set1_epi64x(v), k));
  }
 }
 // 述語 Ge (最小の木) と Le (最大の木) を外れる値。最小の木は x 未満、最大の木は x より大が外れ。
 static constexpr bool out(W v, W x) { return MAX ? x < v : v < x; }
 static __m256i vout(__m256i v, __m256i xv) {
  if constexpr(MAX) {
   if constexpr(sizeof(W) == 4) return _mm256_cmpgt_epi32(v, xv);
   else return _mm256_cmpgt_epi64(v, xv);
  } else {
   if constexpr(sizeof(W) == 4) return _mm256_cmpgt_epi32(xv, v);
   else return _mm256_cmpgt_epi64(xv, v);
  }
 }
 // 塊 p のレーン [j0, 16) で最初に述語を外れるレーン。無ければ -1。塊の外のレーンは PAD なので当たらない。
 static int first_out(const W* p, int j0, W x) {
#if defined(__AVX2__)
  if constexpr(sizeof(W) == 4) {
   const __m256i xv= _mm256_set1_epi32(x);
   const unsigned m0= (unsigned)_mm256_movemask_ps(_mm256_castsi256_ps(vout(ld(p), xv)));
   const unsigned m1= (unsigned)_mm256_movemask_ps(_mm256_castsi256_ps(vout(ld(p + 8), xv)));
   const unsigned m= (m0 | (m1 << 8)) & (~0u << j0);
   return m ? std::countr_zero(m) : -1;
  } else {
   const __m256i xv= _mm256_set1_epi64x(x);
   const unsigned m0= (unsigned)_mm256_movemask_pd(_mm256_castsi256_pd(vout(ld(p), xv)));
   const unsigned m1= (unsigned)_mm256_movemask_pd(_mm256_castsi256_pd(vout(ld(p + 4), xv)));
   const unsigned m2= (unsigned)_mm256_movemask_pd(_mm256_castsi256_pd(vout(ld(p + 8), xv)));
   const unsigned m3= (unsigned)_mm256_movemask_pd(_mm256_castsi256_pd(vout(ld(p + 12), xv)));
   const unsigned m= (m0 | (m1 << 4) | (m2 << 8) | (m3 << 12)) & (~0u << j0);
   return m ? std::countr_zero(m) : -1;
  }
#else
  for(int j= j0; j < 16; ++j)
   if(out(p[j], x)) return j;
  return -1;
#endif
 }
 // 塊 p のレーン [0, j1] で最後に述語を外れるレーン。無ければ -1。
 static int last_out(const W* p, int j1, W x) {
  if(j1 < 0) return -1;
#if defined(__AVX2__)
  if constexpr(sizeof(W) == 4) {
   const __m256i xv= _mm256_set1_epi32(x);
   const unsigned m0= (unsigned)_mm256_movemask_ps(_mm256_castsi256_ps(vout(ld(p), xv)));
   const unsigned m1= (unsigned)_mm256_movemask_ps(_mm256_castsi256_ps(vout(ld(p + 8), xv)));
   const unsigned m= (m0 | (m1 << 8)) & ((2u << j1) - 1);
   return m ? int(std::bit_width(m)) - 1 : -1;
  } else {
   const __m256i xv= _mm256_set1_epi64x(x);
   const unsigned m0= (unsigned)_mm256_movemask_pd(_mm256_castsi256_pd(vout(ld(p), xv)));
   const unsigned m1= (unsigned)_mm256_movemask_pd(_mm256_castsi256_pd(vout(ld(p + 4), xv)));
   const unsigned m2= (unsigned)_mm256_movemask_pd(_mm256_castsi256_pd(vout(ld(p + 8), xv)));
   const unsigned m3= (unsigned)_mm256_movemask_pd(_mm256_castsi256_pd(vout(ld(p + 12), xv)));
   const unsigned m= (m0 | (m1 << 4) | (m2 << 8) | (m3 << 12)) & ((2u << j1) - 1);
   return m ? int(std::bit_width(m)) - 1 : -1;
  }
#else
  for(int j= j1; j >= 0; --j)
   if(out(p[j], x)) return j;
  return -1;
#endif
 }
};
template <class V> constexpr bool use_wide= std::is_integral_v<V> && std::is_signed_v<V> && sizeof(V) <= 8;
template <class V, bool MAX> class Wide {
 using W= std::conditional_t<sizeof(V) <= 4, i32, i64>;  // 塊に置く型
 using Ln= Lanes<W, MAX>;
 static constexpr W PAD= Ln::PAD;
 static constexpr V TI= MAX ? std::numeric_limits<V>::lowest() : std::numeric_limits<V>::max();
 int n= 0, H= 0;
 std::size_t loff[8]= {};  // 段 h (0 は要素、h >= 1 は子の最小) は mem の loff[h] から。写しても壊れないようずれで持つ
 segment_tree_internal::Vec<W> mem;
 W* lv(int h) { return mem.data() + loff[h]; }
 const W* lv(int h) const { return mem.data() + loff[h]; }
 static bool better(W a, W b) {
  if constexpr(MAX) return a > b;
  else return a < b;
 }
 static W best(W a, W b) { return better(b, a) ? b : a; }
 W block_best(int h, int b) const { return Ln::block(lv(h) + (std::size_t(b) << 4)); }
 W lanes_best(int h, int b, int lo, int hi) const { return Ln::lanes(lv(h) + (std::size_t(b) << 4), lo, hi); }
 // 段 h の子 c (l を含む) から下の、[l, 子の終わり) の最小。
 W left_path(int h, int l) const {
  W acc= PAD;
  for(int g= h - 1;; --g) {
   const int sh= 4 * g, b= l >> (sh + 4), j= (l >> sh) & 15;
   if(g == 0 || !(l & ((1 << sh) - 1))) return best(acc, lanes_best(g, b, j, 16));
   if(j < 15) acc= best(acc, lanes_best(g, b, j + 1, 16));
  }
 }
 // 段 h の子 c (r - 1 を含む) から下の、[子の始まり, r) の最小。
 W right_path(int h, int r) const {
  const int x= r - 1;
  W acc= PAD;
  for(int g= h - 1;; --g) {
   const int sh= 4 * g, b= x >> (sh + 4), j= (x >> sh) & 15;
   if(g == 0 || !(r & ((1 << sh) - 1))) return best(acc, lanes_best(g, b, 0, j + 1));
   if(j > 0) acc= best(acc, lanes_best(g, b, 0, j));
  }
 }
 W range_best(int l, int r) const {
  const int x= r - 1;
  int h= H - 1, b= 0;
  for(;;) {
   const int sh= 4 * h, jl= (l >> sh) & 15, jr= (x >> sh) & 15;
   if(h == 0) return lanes_best(0, b, jl, jr + 1);
   const int sm= (1 << sh) - 1;
   if(jl != jr) {
    W res= PAD;
    int fl= jl, fr= jr + 1;
    if(l & sm) res= best(res, left_path(h, l)), fl= jl + 1;
    if(r & sm) res= best(res, right_path(h, r)), fr= jr;
    if(fl < fr) res= best(res, lanes_best(h, b, fl, fr));
    return res;
   }
   if(!(l & sm) && !(r & sm)) return lv(h)[(b << 4) + jl];
   b= (b << 4) + jl, --h;
  }
 }
 // 段 h の子 c の中で、check が最初に偽になる要素を、左から (L) か右から (!L) 探す。m はそれまでの最小。
 template <bool L, class C> int descend(int h, int c, W m, const C& check) const {
  for(int g= h - 1;; --g) {
   int j= L ? 0 : 15;
   for(;; j+= L ? 1 : -1) {
    const W t= best(m, lv(g)[(c << 4) + j]);
    if(!check(V(t))) break;
    m= t;
   }
   if(g == 0) return L ? (c << 4) + j : (c << 4) + j + 1;
   c= (c << 4) + j;
  }
 }
 // 子 (段 h (>= 1) の節 c) の全体が述語を外れる。その中で最初に外れる位置。
 int descend_out(int h, int c, W x) const {
  for(;;) {
   const int j= Ln::first_out(lv(h - 1) + (std::size_t(c) << 4), 0, x);
   if(j < 0) return n;  // ここへは来ない (子の全体が外れるので必ずある)
   if(h == 1) return (c << 4) + j;
   c= (c << 4) + j, --h;
  }
 }
 // 子 (段 h (>= 1) の節 c) の全体が述語を外れる。その中で最後に外れる位置 + 1。
 int descend_out_right(int h, int c, W x) const {
  for(;;) {
   const int j= Ln::last_out(lv(h - 1) + (std::size_t(c) << 4), 15, x);
   if(j < 0) return 0;  // ここへは来ない
   if(h == 1) return (c << 4) + j + 1;
   c= (c << 4) + j, --h;
  }
 }
 // 形の決まった述語を受ける max_right の中身。述語を外れる値 (最小の木は x 未満、最大の木は x より大) を、
 // 段ごとに 16 個の子を 1 回に比べて探し、見つかった子の中を下りる。
 int max_right_out(int l, W x) const {
  assert(0 <= l && l <= n);
  if(l == n) return n;
  // 段 0 の、l を含む塊の残り。
  if(const int j= Ln::first_out(lv(0) + ((l >> 4) << 4), l & 15, x); j >= 0) return ((l >> 4) << 4) + j;
  for(int h= 1; h < H; ++h) {
   const int sh= 4 * h, b= l >> (sh + 4);
   const int j0= ((l >> sh) & 15) + 1;
   if(const int j= Ln::first_out(lv(h) + (std::size_t(b) << 4), j0, x); j >= 0) {
    const int c= (b << 4) + j;
    return (i64(c) << sh) >= n ? n : descend_out(h, c, x);
   }
  }
  return n;
 }
 // 形の決まった述語を受ける min_left の中身。r - 1 から左へ、外れる値の最後の位置を探す。
 int min_left_out(int r, W x) const {
  assert(0 <= r && r <= n);
  if(r == 0) return 0;
  const int y= r - 1;
  // 段 0 の、r - 1 を含む塊の手前まで。
  if(const int j= Ln::last_out(lv(0) + ((y >> 4) << 4), y & 15, x); j >= 0) return ((y >> 4) << 4) + j + 1;
  for(int h= 1; h < H; ++h) {
   const int sh= 4 * h, b= y >> (sh + 4);
   const int j1= ((y >> sh) & 15) - 1;
   if(const int j= Ln::last_out(lv(h) + (std::size_t(b) << 4), j1, x); j >= 0) return descend_out_right(h, (b << 4) + j, x);
  }
  return 0;
 }
 template <class F> void build(const F& init) {
  int cnt[8], nb= std::max((n + 15) >> 4, 1);
  H= 0;
  std::size_t total= 0;
  for(;;) {
   cnt[H++]= nb, total+= std::size_t(nb) << 4;
   if(nb == 1) break;
   nb= (nb + 15) >> 4;
  }
  mem.assign(total, PAD);
  std::size_t o= 0;
  for(int h= 0; h < H; ++h) loff[h]= o, o+= std::size_t(cnt[h]) << 4;
  for(int i= 0; i < n; ++i) lv(0)[i]= W(init(i));
  for(int h= 1; h < H; ++h)
   for(int c= 0; c < cnt[h - 1]; ++c) lv(h)[c]= block_best(h - 1, c);
 }
public:
 Wide()= default;
 explicit Wide(int n): n(n) {
  build([](int) { return TI; });
 }
 Wide(int n, V x): n(n) {
  build([&](int) { return x; });
 }
 Wide(const std::vector<V>& a): n(a.size()) {
  build([&](int i) { return a[i]; });
 }
 template <class F, std::enable_if_t<std::is_invocable_r_v<V, const F&, int>, int> = 0> Wide(int n, const F& init): n(n) { build(init); }
 int size() const { return n; }
 V get(int i) const { return V(lv(0)[i]); }
 V operator[](int i) const { return get(i); }
 [[gnu::always_inline]] void set(int i, V x) {
  Ln::put(lv(0) + ((i >> 4) << 4), i & 15, W(x));
  for(int h= 1, c= i >> 4; h < H; ++h, c>>= 4) {
   const W m= block_best(h - 1, c);
   if(lv(h)[c] == m) break;  // ここから上は変わらない
   Ln::put(lv(h) + ((c >> 4) << 4), c & 15, m);
  }
 }
 // a[i] = op(a[i], x)。値はよくなる向きにしか動かないので、上へ best を取るだけでよい。
 [[gnu::always_inline]] void mul(int i, V x) {
  const W v= W(x);
  for(int h= 0, c= i; h < H; ++h, c>>= 4) {
   if(!better(v, lv(h)[c])) break;
   Ln::put(lv(h) + ((c >> 4) << 4), c & 15, v);
  }
 }
 [[gnu::always_inline]] V prod(int l, int r) const { return l < r ? V(range_best(l, r)) : TI; }
 V all_prod() const { return n ? V(block_best(H - 1, 0)) : TI; }
 // check(prod(l, r)) が真になる最大の r。l から右へ、塊の残りのレーン、その上の段の残りの子と広げて最小を集め、
 // 偽になる子が見つかったらそこへ下りる。
 template <class C> int max_right(int l, const C& check) const {
  assert(0 <= l && l <= n && check(TI));
  if(l == n) return n;
  W m= PAD;
  for(int h= 0; h < H; ++h) {
   const int sh= 4 * h, b= l >> (sh + 4);
   for(int j= ((l >> sh) & 15) + (h > 0); j < 16; ++j) {
    const int c= (b << 4) + j;
    if((i64(c) << sh) >= n) return n;
    const W t= best(m, lv(h)[c]);
    if(!check(V(t))) return h == 0 ? c : descend<true>(h, c, m, check);
    m= t;
   }
  }
  return n;
 }
 // check(prod(l, r)) が真になる最小の l。r - 1 から左へ広げる。
 template <class C> int min_left(int r, const C& check) const {
  assert(0 <= r && r <= n && check(TI));
  if(r == 0) return 0;
  const int x= r - 1;
  W m= PAD;
  for(int h= 0; h < H; ++h) {
   const int sh= 4 * h, b= x >> (sh + 4);
   for(int j= ((x >> sh) & 15) - (h > 0); j >= 0; --j) {
    const int c= (b << 4) + j;
    const W t= best(m, lv(h)[c]);
    if(!check(V(t))) return h == 0 ? c + 1 : descend<false>(h, c, m, check);
    m= t;
   }
  }
  return 0;
 }
 // 形の決まった述語 Ge (値が x 以上) を受ける max_right と min_left。最小の木だけ。
 template <class U> int max_right(int l, Ge<U> g) const requires(!MAX) {
  static_assert(predicate_internal::fits<U, V>, "Ge の値の型は、木の値の型に収まる符号付き整数にしてください (木が long long なら Ge<long long> か Ge<int>)");
  return max_right_out(l, W(g.x));
 }
 template <class U> int min_left(int r, Ge<U> g) const requires(!MAX) {
  static_assert(predicate_internal::fits<U, V>, "Ge の値の型は、木の値の型に収まる符号付き整数にしてください (木が long long なら Ge<long long> か Ge<int>)");
  return min_left_out(r, W(g.x));
 }
 // 形の決まった述語 Le (値が x 以下) を受ける max_right と min_left。最大の木だけ。
 template <class U> int max_right(int l, Le<U> g) const requires(MAX) {
  static_assert(predicate_internal::fits<U, V>, "Le の値の型は、木の値の型に収まる符号付き整数にしてください (木が long long なら Le<long long> か Le<int>)");
  return max_right_out(l, W(g.x));
 }
 template <class U> int min_left(int r, Le<U> g) const requires(MAX) {
  static_assert(predicate_internal::fits<U, V>, "Le の値の型は、木の値の型に収まる符号付き整数にしてください (木が long long なら Le<long long> か Le<int>)");
  return min_left_out(r, W(g.x));
 }
 static_assert(use_wide<V>, "WideMinTree と WideMaxTree は 64 bit 以下の符号付き整数だけを受けます。ほかの型は SegmentTree<monoid::Min<V>> か SegmentTree<monoid::Max<V>> (条件の外では二分木) か BinarySegmentTree を使ってください");
};
template <class V, bool MAX, class M> using Impl= std::conditional_t<use_wide<V>, Wide<V, MAX>, segment_tree_internal::Generic<M>>;
}
template <class V> class SegmentTree<monoid::Min<V>>: public segtree_min_internal::Impl<V, false, monoid::Min<V>> {
 using Base= segtree_min_internal::Impl<V, false, monoid::Min<V>>;
public:
 using Base::Base;
};
template <class V> class SegmentTree<monoid::Max<V>>: public segtree_min_internal::Impl<V, true, monoid::Max<V>> {
 using Base= segtree_min_internal::Impl<V, true, monoid::Max<V>>;
public:
 using Base::Base;
};
// 実装の名前。SegmentTree<monoid::Min<V>> と monoid::Max<V> が V を 64 bit 以下の符号付き整数で受けたときの中身。
template <class V> using WideMinTree= segtree_min_internal::Wide<V, false>;
template <class V> using WideMaxTree= segtree_min_internal::Wide<V, true>;
