#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/util/radix_sort.hpp"
#include "neo/base/core/util/simd.hpp"
// 2 次元の矩形への加算と矩形の和を、全部の操作を先に受け取ってまとめて解く形 (オフライン)。
// 加算する長方形 [l, r) × [d, u) に w を足したあと、長方形 [l, r) × [d, u) の和を答える。
//
// 長方形の加算の、左下 (X, Y) からの和への寄与は
//   w (max(0, X - l) - max(0, X - r)) (max(0, Y - d) - max(0, Y - u))
// で、展開すると角 (l, d), (l, u), (r, d), (r, u) に符号 +, -, -, + で置いた s (X - a) (Y - b)
// の和になる。x = a で角を有効にしながら問いの辺を x の昇順に掃き、
//   S(X, Y) = Σ s (X - a) (Y - b) = Y (X Σ s - Σ s a) - (X Σ s b - Σ s a b)
// を b の順位の Fenwick で読む。4 つの係数は 1 つの節に並べて持つ。間に問いの無い b は同じ順位にまとめる。
// 問いの和は S(r, u) - S(l, u) - S(r, d) + S(l, d)。全体で O((N + Q) log (N + Q))。
// 重みの型 W は、座標を W(n) で作れて + - * のできる型 (ZMod など) を受ける。2^31 以下の法の剰余なら、4 つの係数を
// 0 以上法未満の 32 bit の整数にして 1 命令で足す。
// 節の並べ方と先読みは、reinsirk の sirkit-cpp-library の DataStructure/Static_Rectangle_Add_Rectangle_Sum.cpp (CC0-1.0、
// https://github.com/reinsirk/sirkit-cpp-library) による。
namespace rectangle_add_rectangle_sum_internal {
using u32= std::uint32_t;
using u64= std::uint64_t;
// 4 つの係数 (Σs, Σ s a, Σ s b, Σ s a b) の節。
template <class W> struct Moments {
 std::array<W, 4> v{};
 Moments& operator+=(const Moments& o) {
  for(int i= 0; i < 4; ++i) v[i]+= o.v[i];
  return *this;
 }
};
// 法が 2^31 以下の剰余 (ZMod など) は、整数の値で計算する。
template <class W> concept SmallMod= requires(const W& w) {
 requires std::is_unsigned_v<decltype(w.val())> && sizeof(w.val()) <= 4;
 W::mod(), W(-1LL);
};
struct alignas(16) Packed {
 std::array<u32, 4> v{};
};
}  // namespace rectangle_add_rectangle_sum_internal
template <class T= int, class W= ZMod<998244353>> class RectangleAddRectangleSum {
 static_assert(std::is_integral_v<T> && sizeof(T) <= 8, "RectangleAddRectangleSum の座標 T は 64 bit までの整数の型");
 using u32= std::uint32_t;
 using u64= std::uint64_t;
 struct Rect {
  T l, d, r, u;
 };
 std::vector<Rect> adds_, qs_;
 std::vector<W> ws_;
 // 縦の辺。x、上下の端の y の順位、長方形の番号の 2 倍 (右の辺なら + 1)。
 struct Edge {
  T x;
  u32 b, e, id;
 };
 // 計算のしかた。V は値の型、Node は 4 つの係数の節。make は角 (a, b) に s を置いた節、value は左下から (x, y) までの和。
 struct Plain {
  using V= W;
  using Node= rectangle_add_rectangle_sum_internal::Moments<W>;
  static V from(const W& w) { return w; }
  template <class C> static V coord(C x) { return W(x); }
  static V neg(const V& a) { return -a; }
  static Node make(const V& s, const V& a, const V& b) {
   const V sa= s * a;
   return {{s, sa, s * b, sa * b}};
  }
  static void add(Node& a, const Node& b) { a+= b; }
  static V value(const Node& p, const V& x, const V& y) { return y * (x * p.v[0] - p.v[1]) - (x * p.v[2] - p.v[3]); }
  static V sub(const V& a, const V& b) { return a - b; }
  static W to(const V& a) { return a; }
 };
 struct Modular {
  using V= u32;
  using Node= rectangle_add_rectangle_sum_internal::Packed;
  static u32 mod() { return u32(W::mod()); }
  static V from(const W& w) { return w.val(); }
  template <class C> static V coord(C x) { return W(x).val(); }
  static V neg(V a) { return a ? mod() - a : 0; }
  static V mul(V a, V b) { return V(u64(a) * b % mod()); }
  static Node make(V s, V a, V b) {
   const V sa= mul(s, a);
   return {{s, sa, mul(s, b), mul(sa, b)}};
  }
  static void add(Node& a, const Node& b) {
#ifdef NEO_SIMD
   const __m128i s= _mm_add_epi32(_mm_load_si128((const __m128i*)a.v.data()), _mm_load_si128((const __m128i*)b.v.data()));
   _mm_store_si128((__m128i*)a.v.data(), _mm_min_epu32(s, _mm_sub_epi32(s, _mm_set1_epi32(int(mod())))));
#else
   for(int i= 0; i < 4; ++i) {
    const u32 s= a.v[i] + b.v[i];
    a.v[i]= std::min(s, s - mod());
   }
#endif
  }
  static V value(const Node& p, V x, V y) {
   const auto f= [](V a, V b, V c) { return V((u64(a) * b + mod() - c) % mod()); };
   return f(f(p.v[0], x, p.v[1]), y, f(p.v[2], x, p.v[3]));
  }
  static V sub(V a, V b) { return std::min(a - b, a - b + mod()); }
  static W to(V a) { return W((long long)a); }
 };
 template <class A> std::vector<W> run() const {
  using V= typename A::V;
  using Node= typename A::Node;
  const u32 n= u32(adds_.size()), q= u32(qs_.size());
  struct Item {
   T key;
   u32 id;
  };
  // y の順位。加算の辺は節の番号 (1 始まり)、問いの辺はその手前までの節の数。
  std::vector<Item> it(2 * (std::size_t(n) + q));
  for(u32 i= 0; i < n; ++i) it[2 * i]= {adds_[i].d, 2 * i}, it[2 * i + 1]= {adds_[i].u, 2 * i + 1};
  for(u32 i= 0; i < q; ++i) it[2 * (n + i)]= {qs_[i].d, 2 * (n + i)}, it[2 * (n + i) + 1]= {qs_[i].u, 2 * (n + i) + 1};
  radix_sort(it, [](const Item& a) { return a.key; });
  std::vector<u32> rank(it.size());
  u32 ny= 0;
  bool open= false;
  for(const Item& a: it) {
   if(a.id >= 2 * n) open= false;
   else if(!open) ++ny, open= true;
   rank[a.id]= ny;
  }
  std::vector<Edge> ea(2 * std::size_t(n)), eq(2 * std::size_t(q));
  for(u32 i= 0; i < n; ++i) {
   const u32 b= rank[2 * i], e= rank[2 * i + 1];
   ea[2 * i]= {adds_[i].l, b, e, 2 * i}, ea[2 * i + 1]= {adds_[i].r, b, e, 2 * i + 1};
  }
  for(u32 i= 0; i < q; ++i) {
   const u32 b= rank[2 * (n + i)], e= rank[2 * (n + i) + 1];
   eq[2 * i]= {qs_[i].l, b, e, 2 * i}, eq[2 * i + 1]= {qs_[i].r, b, e, 2 * i + 1};
  }
  const auto by_x= [](const Edge& a) { return a.x; };
  radix_sort(ea, by_x), radix_sort(eq, by_x);
  // 2 の冪の間隔の節が、キャッシュの同じ組に集まらないようにずらす。
  const auto slot= [](u32 i) { return i + (i >> 10); };
  std::vector<Node> t(slot(ny) + 1);
  const auto update= [&](u32 i, const Node& v) {
   for(; i <= ny; i+= i & -i) A::add(t[slot(i)], v);
  };
  const auto prefix= [&](u32 i, V x, V y) {
   Node s{};
   for(; i; i&= i - 1) A::add(s, t[slot(i)]);
   return A::value(s, x, y);
  };
  std::vector<V> out(q);
  const bool big= ny > 4096;
  std::size_t j= 0;
  for(std::size_t i= 0; i < eq.size(); ++i) {
   const Edge& a= eq[i];
   if(big && i + 16 < eq.size()) {
    const Edge& f= eq[i + 16];
    __builtin_prefetch(&qs_[f.id / 2]), __builtin_prefetch(&out[f.id / 2], 1), __builtin_prefetch(&t[slot(f.b)]), __builtin_prefetch(&t[slot(f.e)]);
   }
   for(; j < ea.size() && ea[j].x < a.x; ++j) {
    const Edge& c= ea[j];
    if(big && j + 16 < ea.size()) {
     const Edge& f= ea[j + 16];
     __builtin_prefetch(&adds_[f.id / 2]), __builtin_prefetch(&ws_[f.id / 2]), __builtin_prefetch(&t[slot(f.b)], 1), __builtin_prefetch(&t[slot(f.e)], 1);
    }
    const Rect& r= adds_[c.id / 2];
    V w= A::from(ws_[c.id / 2]);
    if(c.id & 1) w= A::neg(w);
    const V x= A::coord(c.x);
    Node lo= A::make(w, x, A::coord(r.d));
    const Node hi= A::make(A::neg(w), x, A::coord(r.u));
    if(c.b == c.e) A::add(lo, hi);  // 間に問いの無い 2 つの角は、まとめて足す
    else update(c.e, hi);
    update(c.b, lo);
   }
   const Rect& r= qs_[a.id / 2];
   const V x= A::coord(a.x), v= A::sub(prefix(a.e, x, A::coord(r.u)), prefix(a.b, x, A::coord(r.d)));
   V& o= out[a.id / 2];
   o= a.id & 1 ? A::sub(o, A::neg(v)) : A::sub(o, v);
  }
  std::vector<W> ans(q);
  for(u32 i= 0; i < q; ++i) ans[i]= A::to(out[i]);
  return ans;
 }
public:
 // 長方形 [l, r) × [d, u) に w を足す。空の長方形 (l >= r か d >= u) は捨てる。
 void add(T l, T d, T r, T u, W w) {
  if(!(l < r && d < u)) return;
  adds_.push_back({l, d, r, u}), ws_.push_back(std::move(w));
 }
 // 長方形 [l, r) × [d, u) の和の問いを積み、問いの番号 (0 始まり) を返す。
 int sum(T l, T d, T r, T u) {
  qs_.push_back({l, d, r, u});
  return int(qs_.size()) - 1;
 }
 // 問いの番号の順に、和を返す。
 std::vector<W> solve() const {
  if(adds_.empty() || qs_.empty()) return std::vector<W>(qs_.size());
  if constexpr(rectangle_add_rectangle_sum_internal::SmallMod<W>)
   if(u32(W::mod()) <= 1u << 31) return run<Modular>();
  return run<Plain>();
 }
};
