#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/util/argsort.hpp"
#include "neo/base/core/util/radix_sort.hpp"
#include "neo/base/core/util/simd.hpp"
// 長方形の加算と点の取得を、全部の操作を先に受け取ってまとめて解く形 (オフライン)。
// 長方形の左右の辺と問いを時刻の順に番号で並べ、時刻の分割統治で解く。
// 区間を前半と後半に分け、前半の長方形が後半の問いに与える分を、x の順の走査で求める。
// 左の辺で y の区間に w を足し、右の辺で引き、問いで 1 点の値を読む。
// 問いに影響しない両端の出来事は捨て、長方形が続いたあと問いに移る境目で分けると、分ける回数が減る。
// 小さくなった区間は、長方形と問いの組を直接調べる。
// 全体で O((N + Q) log^2(N + Q))。
// 座標は、長方形の辺と問いのうち数の少ないほうを基準に小さい番号へ直す。多いほうは並べず、表と二分探索で番号を引く。
// W は + と単項の - のある型 (可換群) を受ける。64 bit 以下の整数なら、値を 8 個か 16 個ずつ束ねた木と、8 個ずつの比較を使う。
// 分割の選び方と束ねた木は、reinsirk の sirkit-cpp-library の DataStructure/Offline_Rectangle_Add_Point_Get.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library) による。
// 全部の操作を先に渡せるなら、オンラインの RectangleAddPointGet (neo/base/ds/2d/RectangleAddPointGet.hpp) より速い。
namespace offline_rectangle_add_point_get_internal {
using u32= std::uint32_t;
using u64= std::uint64_t;
// 1 つの出来事。辺なら y の順位の区間 [b, e) と足す値 w、問いなら y の順位 b と、e に QUERY | 問いの番号。
constexpr u32 QUERY= 1u << 31;
template <class V> struct Event {
 u32 b, e;
 V w;
};
// 区間 [b, e) への加算と、1 点の値の取得。添字は 0 以上 n 以下。clear は、add で触った所を 0 に戻す。
template <class V> class Fenwick {
 std::vector<V> t;
 // 2 つの端から親をたどり、出会った所でやめる (その先では足す分と引く分が打ち消し合う)。
 template <class F> static void walk(u32 n, u32 b, u32 e, F&& f) {
  for(++b, ++e; b != e;)
   if(b < e) f(b, true), b= std::min(b + (b & -b), n);
   else f(e, false), e= std::min(e + (e & -e), n);
 }
public:
 Fenwick(u32 n, bool): t(n + 3) {}
 void add(u32 b, u32 e, const V& w) {
  const V m= -w;
  walk(u32(t.size()) - 1, b, e, [&](u32 i, bool l) { t[i]+= l ? w : m; });
 }
 void clear(u32 b, u32 e) {
  walk(u32(t.size()) - 1, b, e, [&](u32 i, bool) { t[i]= V(); });
 }
 void clear() { std::fill(t.begin(), t.end(), V()); }
 std::size_t size() const { return t.size(); }
 V get(u32 i) const {
  V s= V();
  for(++i; i; i&= i - 1) s+= t[i];
  return s;
 }
};
// 64 bit の整数用。差の列を 2^S 個ずつ束ねた段を重ねる。加算は、両端が同じ束に入る段までの 2 か所ずつ、取得は、段ごとに束の先頭
// からの和をまとめて取る。加算が取得よりずっと多いなら、段の少ない 16 個の束にする。
class WideTree {
 std::vector<u64> buf;
 std::array<u64*, 12> layer;
 u32 S, levels= 0;
 template <u32 B> u64 sum(u32 end) const {
  static constexpr u32 F= 1u << B;
#ifdef NEO_SIMD
  alignas(32) static constexpr auto mask= [] {
   std::array<std::array<u64, F>, F> t{};
   for(u32 i= 0; i < F; ++i)
    for(u32 k= 0; k < i; ++k) t[i][k]= ~u64(0);
   return t;
  }();
  __m256i s= _mm256_setzero_si256();
  for(u32 j= 0; j < levels; ++j, end>>= B) {
   const u64 *p= layer[j] + (end & ~(F - 1)), *m= mask[end & (F - 1)].data();
   for(u32 k= 0; k < F; k+= 4) s= _mm256_add_epi64(s, _mm256_and_si256(_mm256_loadu_si256((const __m256i*)(p + k)), _mm256_loadu_si256((const __m256i*)(m + k))));
  }
  alignas(32) u64 r[4];
  _mm256_store_si256((__m256i*)r, s);
  return r[0] + r[1] + r[2] + r[3];
#else
  u64 s= 0;
  for(u32 j= 0; j < levels; ++j, end>>= B)
   for(u32 k= end & ~(F - 1); k < end; ++k) s+= layer[j][k];
  return s;
#endif
 }
public:
 WideTree(u32 n, bool many_adds): S(3 + many_adds) {
  std::size_t at= 0, off[12];
  for(u32 w= n; w; w>>= S) off[levels++]= at, at+= ((w >> S) + 1) << S;
  buf.assign(at + 8, 0);
  const std::size_t pad= (0 - reinterpret_cast<std::uintptr_t>(buf.data()) / 8) % 8;  // 64 byte の境界にそろえる
  for(u32 j= 0; j < levels; ++j) layer[j]= buf.data() + pad + off[j];
 }
 void add(u32 b, u32 e, u64 w) {
  for(u32 j= 0; b != e; ++j, b>>= S, e>>= S) layer[j][b]+= w, layer[j][e]-= w;
 }
 void clear(u32 b, u32 e) {
  for(u32 j= 0; b != e; ++j, b>>= S, e>>= S) layer[j][b]= layer[j][e]= 0;
 }
 void clear() { std::fill(buf.begin(), buf.end(), 0); }
 std::size_t size() const { return buf.size(); }
 u64 get(u32 i) const { return S == 3 ? sum<3>(i + 1) : sum<4>(i + 1); }
};
// 座標を、列 c を基準に 0 以上 size 以下の番号へ直す。
// 番号は、up なら c の値のうち v 以下のもの、そうでなければ v より小さいものの種類の数。
// c の幅が limit 未満なら、値の種類を数える代わりに最小値との差を使い、c を並べない。
// 種類の数は、差の上の bit で引いた範囲の中を二分探索して求める。
template <class T> class Ranks {
 using U= std::make_unsigned_t<T>;
 std::vector<T> s;
 std::vector<u32> head;
 T lo, hi;
 int shift= -1;  // 負なら差をそのまま番号にする
 bool up;
 U diff(T v) const { return U(U(v) - U(lo)); }
public:
 u32 size;
 Ranks(std::vector<T> c, u64 limit, bool up): s(std::move(c)), lo(s[0]), hi(s[0]), up(up) {
  for(T x: s) lo= std::min(lo, x), hi= std::max(hi, x);
  if(const U d= diff(hi); d < limit) {
   size= u32(d) + 1;
   return;
  }
  radix_sort(s, [](T x) { return x; });
  s.erase(std::unique(s.begin(), s.end()), s.end());
  size= u32(s.size());
  shift= std::max(0, int(std::bit_width(diff(hi))) - std::min(17, int(std::bit_width(size)) + 1));
  head.assign((std::size_t(diff(hi)) >> shift) + 2, 0);
  for(T x: s) ++head[(std::size_t(diff(x)) >> shift) + 1];
  for(std::size_t i= 1; i < head.size(); ++i) head[i]+= head[i - 1];
  s.resize(size + 4, std::numeric_limits<T>::max());
 }
 u32 operator()(T v) const {
  if(up) {
   if(v >= hi) return size;
   ++v;
  }
  if(v <= lo) return 0;
  if(v > hi) return size;
  if(shift < 0) return u32(diff(v));
  const std::size_t k= std::size_t(diff(v)) >> shift;
  u32 at= head[k];
  for(u32 len= head[k + 1] - at; len > 4; len-= len / 2) at+= s[at + len / 2 - 1] < v ? len / 2 : 0;
  const T* const p= s.data() + at;
  return at + (p[0] < v) + (p[1] < v) + (p[2] < v) + (p[3] < v);
 }
};
template <class V> struct Solver {
 static constexpr bool WORD= std::is_same_v<V, u64>;
 using Tree= std::conditional_t<WORD, WideTree, Fenwick<V>>;
 // 直接調べる長方形の数の上限と、区間の長さの上限。
 static constexpr u32 RECTS= WORD ? 256 : 32, EVENTS= WORD ? 512 : 64;
 const std::vector<Event<V>>& ev;
 const std::vector<u32>& pos;  // x の番号
 std::vector<V>& out;
 Tree& tree;
 bool query(u32 i) const { return ev[i].e >> 31; }
 // 時刻 [l, r) の長方形と問いの組を全部調べる。
 void direct(u32 l, u32 r) {
  alignas(32) std::array<u32, RECTS + 8> x0, x1, y0, y1;
  alignas(32) std::array<V, RECTS + 8> w;
  u32 k= 0;
  for(u32 i= l; i < r; ++i) {
   const Event<V>& a= ev[i];
   if(!query(i)) {
    x0[k]= pos[i], x1[k]= pos[i + 1], y0[k]= a.b, y1[k]= a.e, w[k++]= a.w, ++i;
    continue;
   }
   const u32 x= pos[i], y= a.b;
   V s= V();
   u32 j= 0;
#ifdef NEO_SIMD
   if constexpr(WORD) {
    const __m256i px= _mm256_set1_epi32(int(x)), py= _mm256_set1_epi32(int(y));
    __m256i t= _mm256_setzero_si256();
    for(; j + 8 <= k; j+= 8) {
     const auto at= [&](const auto& v) { return _mm256_load_si256((const __m256i*)(v.data() + j)); };
     const __m256i in= _mm256_andnot_si256(_mm256_or_si256(_mm256_cmpgt_epi32(at(x0), px), _mm256_cmpgt_epi32(at(y0), py)), _mm256_and_si256(_mm256_cmpgt_epi32(at(x1), px), _mm256_cmpgt_epi32(at(y1), py)));
     t= _mm256_add_epi64(t, _mm256_and_si256(_mm256_cvtepi32_epi64(_mm256_castsi256_si128(in)), _mm256_load_si256((const __m256i*)(w.data() + j))));
     t= _mm256_add_epi64(t, _mm256_and_si256(_mm256_cvtepi32_epi64(_mm256_extracti128_si256(in, 1)), _mm256_load_si256((const __m256i*)(w.data() + j + 4))));
    }
    alignas(32) u64 v[4];
    _mm256_store_si256((__m256i*)v, t);
    s= v[0] + v[1] + v[2] + v[3];
   }
#endif
   for(; j < k; ++j)
    if(int(x - x0[j] < x1[j] - x0[j]) & int(y - y0[j] < y1[j] - y0[j])) s+= w[j];
   out[a.e ^ QUERY]+= s;
  }
 }
 // ids[0, r - l) は、時刻 [l, r) の出来事を x の順に並べたもの。buf は同じ長さの作業領域。
 void divide(u32* ids, u32* buf, u32 l, u32 r) {
  // 初めの長方形より前の問いと、終わりの問いより後の長方形は、この区間では何も起こさない。
  u32 b= l, e= r;
  while(b < e && query(b)) ++b;
  while(b < e && !query(e - 1)) --e;
  if(b == e) return;
  u32 g= b;  // 初めの長方形の続きが終わる所
  while(!query(g)) g+= 2;
  const u32 len= e - b, points= (ev[e - 1].e - ev[g].e) + 1, rects= (len - points) / 2;
  if(len <= EVENTS || rects <= RECTS) return direct(b, e);
  u32 m= g;
  if(g - b < 2 * rects && g - b < len / 4) {
   // 真ん中に近い、長方形から問いに移る境目。遠ければ真ん中にし、左右の辺が分かれないようにする。
   const u32 mid= b + len / 2;
   m= mid;
   if(query(m)) while(query(m - 1)) --m;
   else while(!query(m)) ++m;
   if(m - b < len / 4 || e - m < len / 4) {
    u32 h= m= mid;
    while(!query(h - 1)) --h;
    if(!query(mid)) m+= (mid - h) & 1;
   }
  }
  u32 *p= buf, *q= buf + (m - b);
  const u32 n= r - l;
  for(u32 j= 0; j < n; ++j) {
   if(j + 16 < n) __builtin_prefetch(&ev[ids[j + 16]]);
   const u32 i= ids[j];
   if(i - b >= len) continue;
   const Event<V>& a= ev[i];
   if(i < m) {
    *p++= i;
    if(!(a.e >> 31)) tree.add(a.b, a.e, a.w);
   } else {
    *q++= i;
    if(a.e >> 31) out[a.e ^ QUERY]+= tree.get(a.b);
   }
  }
  if(m - b >= tree.size() / 128) tree.clear();
  else
   for(u32* j= buf; j != p; ++j)
    if(const Event<V>& a= ev[*j]; !(a.e >> 31)) tree.clear(a.b, a.e);
  if(m != g) divide(buf, ids, b, m);
  divide(p, ids + (m - b), m, e);
 }
};
}  // namespace offline_rectangle_add_point_get_internal
template <class T= int, class W= long long> class OfflineRectangleAddPointGet {
 static_assert(std::is_integral_v<T> && sizeof(T) <= 8, "OfflineRectangleAddPointGet の座標 T は 64 bit までの整数の型");
 using u32= std::uint32_t;
 using u64= std::uint64_t;
 // 32 bit までの法の剰余 (ZMod など) は、代表の整数の和を 64 bit で求め、最後に余りを取る。
 static constexpr bool MOD= requires(const W& w) {
  requires std::is_unsigned_v<decltype(w.val())> && sizeof(w.val()) <= 4;
  W::mod(), W(-1LL);
 };
 using V= std::conditional_t<MOD || (std::is_integral_v<W> && sizeof(W) <= 8), std::uint64_t, W>;
 static V to_value(const W& w) {
  if constexpr(MOD) return w.val();
  else return V(w);
 }
 struct Rect {
  T l, d, r, u;
  W w;
 };
 struct Query {
  T x, y;
  u32 time;
 };
 // 伸ばすときに写しを作らないように、vector でなく deque に積む。
 std::deque<Rect> rects_;
 std::deque<Query> queries_;
public:
 // 長方形 [l, r) × [d, u) に w を足す。中身が空の長方形 (l >= r か d >= u) は捨てる。
 [[gnu::always_inline]] void add(T l, T d, T r, T u, W w) {
  if(!(l < r && d < u)) return;
  rects_.push_back({l, d, r, u, std::move(w)});
 }
 // その時点の点 (x, y) の値を問い、問いの番号 (0 始まり) を返す。
 [[gnu::always_inline]] int get(T x, T y) {
  queries_.push_back({x, y, u32(rects_.size())});
  return int(queries_.size()) - 1;
 }
 // 問いの番号の順に、点の値を返す。
 std::vector<W> solve() const {
  using namespace offline_rectangle_add_point_get_internal;
  const u32 q= u32(queries_.size()), n= q ? queries_.back().time : 0;
  std::vector<W> ans(q);
  if(!n) return ans;
  // 長方形の辺と問いのうち、少ないほうの座標を基準に番号を決める。
  const bool up= 2 * std::size_t(n) < q;
  const auto ranks= [&](T Rect::*a, T Rect::*b, T Query::*z, u64 limit) {
   std::vector<T> c;
   c.reserve(up ? 2 * n : q);
   if(up)
    for(auto r= rects_.begin(), e= r + n; r != e; ++r) c.push_back((*r).*a), c.push_back((*r).*b);
   else
    for(const Query& t: queries_) c.push_back(t.*z);
   return Ranks<T>(std::move(c), limit, up);
  };
  // y の番号の数は木の大きさになるので、差を使うのは幅が狭いときだけ。x は 31 bit に収まればよい。
  const Ranks<T> ys= ranks(&Rect::d, &Rect::u, &Query::y, 2 * u64(up ? 2 * n : q) + 64), xs= ranks(&Rect::l, &Rect::r, &Query::x, (1u << 31) - 2);
  // 出来事を時刻の順に並べる。x か y の区間に問いが 1 つも入らない長方形は捨てる。
  const std::size_t cap= 2 * std::size_t(n) + q;
  std::vector<Event<V>> ev(cap);
  std::vector<u32> pos(cap);
  u32 m= 0;
  const auto put= [&](u32 x, u32 b, u32 e, const V& w) { pos[m]= x, ev[m++]= {b, e, w}; };
  auto r= rects_.begin();
  u32 i= 0, k= 0;
  for(const Query& a: queries_) {
   for(; k < a.time; ++k, ++r) {
    const u32 x0= xs(r->l), x1= xs(r->r);
    if(x0 == x1) continue;
    const u32 b= ys(r->d), e= ys(r->u);
    if(b == e) continue;
    const V w= to_value(r->w);
    put(x0, b, e, w), put(x1, b, e, -w);
   }
   put(xs(a.x), ys(a.y), QUERY | i++, V());
  }
  ev.resize(m), pos.resize(m);
  std::vector<u32> ids= argsort<u32>(pos), buf(m);
  std::vector<V> out(q);
  typename Solver<V>::Tree tree(ys.size, (m - q) / 2 >= 2 * q);
  Solver<V>{ev, pos, out, tree}.divide(ids.data(), buf.data(), 0, m);
  for(i= 0; i < q; ++i) {
   if constexpr(MOD) ans[i]= W((long long)out[i]);
   else ans[i]= W(out[i]);
  }
  return ans;
 }
};
