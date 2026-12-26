#pragma once
#include "neo/base/core/algebra/monoid/AddSum.hpp"
#include "neo/base/ds/range/SegmentTree.hpp"
#include "neo/base/core/util/simd.hpp"
// 区間加算と区間和 monoid::AddSum<T>。SegmentTree<monoid::AddSum<T>> は、T が 64 bit 以下の整数か、法が 32 bit に収まる剰余の
// 型 (ZMod など) なら、区間加算を差分の配列 d (d[l] += x、d[r] -= x) に読み替えて、節を 8 個に広げた接頭辞和の木 (monoid::Sum の木の写し) を 2 本持つ形に
// なる。a[0..p) の和は、初めの値の接頭辞和 S0[p] と、b1 = Σ_{j<p} d[j] と b2 = Σ_{j<p} d[j] j を使って
// S0[p] + p b1 - b2 で出す (BIT を 2 本使う定番の形と同じ)。区間の和は 2 つの接頭辞の 4 本の和を同じループで読む。
// 区間の加算は 2 本の木に 2 点ずつ足す。値は u64 の桁あふれのまま計算し、差を T に戻すので、T の範囲に収まる和は
// 正しく出る。剰余の型では、木には 0 以上法以下の代表値をそのまま足していき (2^32 回足しても u64 に収まる)、読むときに余りを取る。
// max_right と min_left は、2 本の木の累積を根から下りながら各境目で接頭辞の和を出して O(log n) で決める。
// それ以外の T は二分木の汎用の形になる。
namespace segtree_add_sum_internal {
using u64= unsigned long long;
constexpr int LB= 3, B= 1 << LB;
// mask[B - 1 - s + j] は j > s のとき全部 1。s 番目より後ろのレーンを選ぶ窓。
struct Mask {
 alignas(64) u64 v[2 * B];
 constexpr Mask(): v{} {
  for(int j= 0; j < B; ++j) v[B + j]= ~0ull;
 }
};
inline constexpr Mask mask{};
// 位置 [0, n) への 1 点の加算と、[0, r) の和 (0 <= r <= n) を持つ 8 分木。最初はすべて 0。
class Prefix {
 int H= 0;
 std::size_t loff[24]= {};  // 段 h の表は mem の loff[h] から (写しても壊れないよう、ポインタでなくずれで持つ)
 segment_tree_internal::Vec<u64> mem;
 u64* L(int h) { return mem.data() + loff[h]; }
public:
 Prefix()= default;
 explicit Prefix(int n) {
  const std::size_t N= n;
  H= 1;
  while((N >> (H * LB)) != 0) ++H;
  std::size_t total= 0;
  for(int h= 0; h < H; ++h) loff[h]= total, total+= ((N >> ((h + 1) * LB)) + 1) << LB;
  mem.assign(total, 0);
 }
 int height() const { return H; }
 const u64* level(int h) const { return mem.data() + loff[h]; }
 [[gnu::always_inline]] void add(int p, u64 x) {
  const __m256i xv= _mm256_set1_epi64x((long long)x);
  for(int h= 0; h < H; ++h) {
   const std::size_t c= std::size_t(p) >> (h * LB);
   u64* blk= L(h) + ((c >> LB) << LB);
   const u64* m= mask.v + (B - 1 - (c & (B - 1)));
   const __m256i v0= _mm256_load_si256((const __m256i*)blk), v1= _mm256_load_si256((const __m256i*)(blk + 4));
   const __m256i m0= _mm256_loadu_si256((const __m256i*)m), m1= _mm256_loadu_si256((const __m256i*)(m + 4));
   _mm256_store_si256((__m256i*)blk, _mm256_add_epi64(v0, _mm256_and_si256(m0, xv)));
   _mm256_store_si256((__m256i*)(blk + 4), _mm256_add_epi64(v1, _mm256_and_si256(m1, xv)));
  }
 }
 [[gnu::always_inline]] u64 prefix(int r) const {
  u64 s= 0;
  for(int h= 0; h < H; ++h) s+= level(h)[std::size_t(r) >> (h * LB)];
  return s;
 }
};
// 木に足す値と、木の和から元の値への戻し方。整数は u64 の桁あふれのまま計算する。
template <class V, class= void> struct Ring {
 static constexpr bool ok= std::is_integral_v<V> && !std::is_same_v<V, bool> && sizeof(V) <= 8;
 static constexpr u64 enc(V x) { return u64(x); }
 static constexpr u64 neg(u64 d) { return -d; }
 static constexpr u64 mul(u64 d, u64 p) { return d * p; }
 // 接頭辞 [0, p) の和 s0 + p b1 - b2
 static constexpr u64 at(u64 s0, u64 p, u64 b1, u64 b2) { return s0 + p * b1 - b2; }
 static constexpr V diff(u64 r, u64 l) { return V(r - l); }
};
// 法が 32 bit に収まる剰余の型。at は法未満の値を返す。
template <class V> struct Ring<V, std::void_t<decltype(V::raw(0u)), decltype(V::mod()), decltype(V().val())>> {
 static constexpr bool ok= sizeof(V) == 4 && std::is_constructible_v<V, u64>;
 static constexpr u64 enc(V x) { return x.val(); }
 static constexpr u64 neg(u64 d) { return V::mod() - d; }
 static constexpr u64 mul(u64 d, u64 p) { return V(d * p).val(); }
 static constexpr u64 at(u64 s0, u64 p, u64 b1, u64 b2) { return V(s0 + p * V(b1).val() + neg(V(b2).val())).val(); }
 static constexpr V diff(u64 r, u64 l) { return V::raw(unsigned(r)) - V::raw(unsigned(l)); }
};
template <class V> constexpr bool use_wide= Ring<V>::ok;
template <class V> class Wide {
 using R= Ring<V>;
 int n= 0;
 segment_tree_internal::Vec<u64> s0;  // 初めの値の接頭辞和
 Prefix b1, b2;
 template <class F> void build(const F& init) {
  s0.assign(n + 1, 0);
  for(int i= 0; i < n; ++i) s0[i + 1]= R::at(s0[i] + R::enc(V(init(i))), 0, 0, 0);
  b1= Prefix(n), b2= Prefix(n);
 }
 u64 prefix(int p) const { return R::at(s0[p], p, b1.prefix(p), b2.prefix(p)); }
 // 段 h (0..H-1) の節 b の [節の始まり, x] を右から見る。a1, a2 は節の始まりでの B1 と B2。
 // 節の始まりまで伸ばせたら -1 を返し、見つかったら答えの位置 (の 1 つ右) を返す。
 template <class C> int partial_left(int x, int h, int b, u64 sr, u64 a1, u64 a2, const C& check) const {
  const int sh= h * LB;
  const std::size_t start= std::size_t(b) << (sh + LB);
  const int jx= (x >> sh) & (B - 1);
  if(h == 0) {
   // 子は葉 (位置そのもの)。x から左へ 1 つずつ見る。
   for(int j= jx; j >= 0; --j) {
    const std::size_t p= start + std::size_t(j);
    if(!check(R::diff(sr, R::at(s0[p], p, a1 + b1.level(0)[(b << LB) + j], a2 + b2.level(0)[(b << LB) + j])))) return int(p + 1);
   }
   return -1;
  }
  // 先に x を含むレーンを下り、そのあと左の兄弟を右から見る。
  const u64 c1= a1 + b1.level(h)[(b << LB) + jx], c2= a2 + b2.level(h)[(b << LB) + jx];
  if(const int res= partial_left(x, h - 1, (b << LB) + jx, sr, c1, c2, check); res >= 0) return res;
  for(int j= jx - 1; j >= 0; --j) {
   const std::size_t p= start + (std::size_t(j) << sh);
   const u64 e1= a1 + b1.level(h)[(b << LB) + j], e2= a2 + b2.level(h)[(b << LB) + j];
   if(!check(R::diff(sr, R::at(s0[p], p, e1, e2)))) return full_left(h, b, j, sr, e1, e2, check);
  }
  return -1;
 }
 // 段 h (1 以上) のレーン (節 b の j) の全体を左に伸ばすと偽。答えはレーンの中にある。
 // a1, a2 はレーンの始まりでの B1 と B2。
 template <class C> int full_left(int h, int b, int j, u64 sr, u64 a1, u64 a2, const C& check) const {
  const int sh= h * LB;
  const std::size_t start= (std::size_t(b) << (sh + LB)) + (std::size_t(j) << sh);
  if(h == 0) return int(start + 1);
  const int cb= (b << LB) + j;
  for(int j2= B - 1; j2 >= 0; --j2) {
   const std::size_t p= start + (std::size_t(j2) << (sh - LB));
   const u64 e1= a1 + b1.level(h - 1)[(cb << LB) + j2], e2= a2 + b2.level(h - 1)[(cb << LB) + j2];
   if(!check(R::diff(sr, R::at(s0[p], p, e1, e2)))) return full_left(h - 1, cb, j2, sr, e1, e2, check);
  }
  return int(start);  // ここには来ない (レーンの全体が偽と分かっている)
 }
public:
 Wide()= default;
 explicit Wide(int n): n(n) {
  build([](int) { return V(); });
 }
 Wide(int n, V x): n(n) {
  build([&](int) { return x; });
 }
 Wide(const std::vector<V>& a): n(a.size()) {
  build([&](int i) { return a[i]; });
 }
 template <class F, std::enable_if_t<std::is_invocable_r_v<V, const F&, int>, int> = 0> Wide(int n, const F& init): n(n) { build(init); }
 int size() const { return n; }
 V get(int i) const { return prod(i, i + 1); }
 V operator[](int i) const { return get(i); }
 void set(int i, V x) { apply(i, i + 1, R::diff(R::enc(x), R::enc(get(i)))); }
 void mul(int i, V x) { apply(i, i + 1, x); }
 // [l, r) の和。2 つの接頭辞の b1 と b2 (4 本) を同じループで読む。
 [[gnu::always_inline]] V prod(int l, int r) const {
  const int H= b1.height();
  u64 x1= 0, y1= 0, x2= 0, y2= 0;
  for(int h= 0; h < H; ++h) {
   const std::size_t il= std::size_t(l) >> (h * LB), ir= std::size_t(r) >> (h * LB);
   const u64 *p= b1.level(h), *q= b2.level(h);
   x1+= p[il], y1+= p[ir], x2+= q[il], y2+= q[ir];
  }
  return R::diff(R::at(s0[r], r, y1, y2), R::at(s0[l], l, x1, x2));
 }
 V all_prod() const { return R::diff(prefix(n), 0); }
 [[gnu::always_inline]] void apply(int l, int r, V x) {
  if(l >= r) return;
  const u64 d= R::enc(x), e= R::neg(d);
  b1.add(l, d), b2.add(l, R::mul(d, l));
  if(r < n) b1.add(r, e), b2.add(r, R::mul(e, r));
 }
 // check(prod(l, r)) が真になる最大の r。[l, x) の和を S(x) - S(l) で出し、8 分木を根から下りながら
 // 各境目の値を比べる。x <= l の境目は空区間なので飛ばす。
 template <class C> int max_right(int l, const C& check) const {
  assert(0 <= l && l <= n && check(V()));
  if(l == n) return n;
  const int H= b1.height();
  const u64 sl= prefix(l);
  u64 a1= 0, a2= 0;  // 段を下りながら、塊の始まりでの B1 と B2
  std::size_t b= 0;
  for(int h= H - 1;; --h) {
   const int sh= h * LB;
   const std::size_t start= b << (sh + LB);
   int jb= 0;
   for(int j= 1; j < B; ++j) {
    const std::size_t x= start + (std::size_t(j) << sh);
    if(x > std::size_t(n)) break;
    if(x > std::size_t(l)) {
     if(!check(R::diff(R::at(s0[x], x, a1 + b1.level(h)[(b << LB) + j], a2 + b2.level(h)[(b << LB) + j]), sl))) break;
    }
    jb= j;
   }
   if(h == 0) return int(start + jb);
   a1+= b1.level(h)[(b << LB) + jb], a2+= b2.level(h)[(b << LB) + jb], b= (b << LB) + jb;
  }
 }
 // check(prod(l, r)) が真になる最小の l。[l, r) の和を S(r) - S(l) で出し、r - 1 を含む節を根から
 // 下りながら、左の兄弟の境目の S(l) を右から比べる。x >= r の境目は空区間なので飛ばす。
 template <class C> int min_left(int r, const C& check) const {
  assert(0 <= r && r <= n && check(V()));
  if(r == 0) return 0;
  const int res= partial_left(r - 1, b1.height() - 1, 0, prefix(r), 0, 0, check);
  return res < 0 ? 0 : res;
 }
 static_assert(use_wide<V>, "WideAddSumTree は 64 bit 以下の整数 (bool を除く) と、法が 32 bit に収まる剰余の型だけを受けます。ほかの型は SegmentTree<monoid::AddSum<V>> か BinarySegmentTree を使ってください");
};
template <class V> using Impl= std::conditional_t<use_wide<V>, Wide<V>, segment_tree_internal::Generic<monoid::AddSum<V>>>;
}
template <class V> class SegmentTree<monoid::AddSum<V>>: public segtree_add_sum_internal::Impl<V> {
 using Base= segtree_add_sum_internal::Impl<V>;
public:
 using Base::Base;
};
// 実装の名前。SegmentTree<monoid::AddSum<V>> が V を整数か剰余の型で受けたときの中身。
template <class V> using WideAddSumTree= segtree_add_sum_internal::Wide<V>;
