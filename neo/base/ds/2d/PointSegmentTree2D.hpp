#pragma once
// 2 次元の点の集合に対する可換モノイドの範囲積。点は初めに全部渡し、値はあとから 1 点ずつ変えられる。
//   PointSegmentTree2D<M> t(x, y, v);         // 点 (x[i], y[i]) に値 v[i]。M は T、ti、op を持つ
//   t.prod(l, d, r, u);              // [l, r) x [d, u) に入る点の値の積
//   t.set(i, a);  t.mul(i, a);       // 点 i の値を a に、op(今の値, a) にする
//   t.set(x, y, a);  t.mul(x, y, a); // 座標で点を指す形。その座標に点が無ければ何もしない
// 座標の型は PointSegmentTree2D<M, long long> のように 2 番目の引数で渡す。
//
// x の順位 (値の種類の中での順位) の bit を上から見て、点を振り分ける (wavelet matrix と同じ並べ方)。段 s の節は順位の 2^s 個ずつの
// 区間で、段の配列の中で連続し、その中は y の順に並ぶ。左右への振り分けは bit の列と popcount で数える。段の配列 1 本の上に木を
// 1 つ置けば、どの節の中の範囲も、その木の範囲積で引ける。
// 節の点が 16 個以下になる段で止め、そこから下は点を直接見る。x と y は、値の種類の少ない方を振り分けに使う。
// 段の木は、写しの軽い型なら 64 byte に収まる数ずつまとめる (読む行の数とメモリが減る)。ほかの型は 2 個ずつ。値が整数か
// 浮動小数なら、端の組は、範囲の外を単位元に替えて決まった回数で回す (SIMD になり、分岐の予測も外れない)。値が数でも演算が重い
// とき (最大公約数など) は、3 番目の引数に false を渡すと 2 個ずつの木になる。
// 構築 O(N log N)、1 点の更新と長方形の積は O(log^2 N)。記憶は 1 段あたり値 1.1 N 個ほど (2 個ずつなら 2 N 個) と 2 N bit。
// 書き方は procon-judge の yosupo-point-add-rectangle-sum、yuki-1625、atcoder-s8pc-1-h で比べた (seg2d_g*)。
// M が monoid::Sum<W> で、W が加減のできる型 (+、-、+=、-=) で浮動小数でなく、座標の型 X が整数 (bool を除く) なら、
// 和に特化した速い形 (PointAddRectangleSum と同じ wavelet matrix と段ごとの BIT) に切り替わる。LIGHT は使わない。
// それ以外の M と W は、下の汎用の形のまま。
#include <algorithm>
#include <bit>
#include <concepts>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/monoid/Sum.hpp"
#include "neo/base/core/util/argsort.hpp"
#include "neo/base/core/util/compress.hpp"
#include "neo/base/core/util/sort_unique.hpp"
#include "neo/base/ds/2d/PointAddRectangleSum.hpp"

namespace point_segment_tree_2d_internal {
// 写しと演算が軽いとみなす値の型。
template <class T> inline constexpr bool light= std::is_trivially_copy_constructible_v<T> && std::is_trivially_destructible_v<T> && sizeof(T) <= 8;
template <class M, class X, bool LIGHT> class Generic {
 using T= typename M::T;
 using u64= unsigned long long;
 static constexpr bool fixed= LIGHT && std::is_arithmetic_v<T>;            // 端の組を決まった回数で回すか
 static constexpr int G= !LIGHT ? 1 : sizeof(T) <= 4 ? 4 : 3, B= 1 << G;  // 段の木で 2^G 個ずつまとめる
 struct Word {
  u64 b;       // 左へ行く点の印
  unsigned c;  // この語より前の、左へ行く点の数
 };
 bool sw= false;                                    // x と y を入れ替えて持つか
 int n= 0, top= 0, low= 0, stride= 0, width= 0;     // 一番上の段と一番下の段、段ごとの Word と値の数
 int hs[33]= {}, hi[33]= {}, mid[33]= {};           // 高さ h の列の始まり、段の木の高さ、段で左へ行く点の数
 std::vector<X> xs, ys;                             // x の値の種類と、(y, x) の順の y
 std::vector<int> at, id, rx;                       // 点の番号から (y, x) の順の位置、その逆、(y, x) の順の x の順位
 std::vector<Word> w;
 std::vector<unsigned char> lo;                     // 一番下の段の点の、順位の下 low bit
 std::vector<T> val;
 const Word* row(int s) const { return w.data() + std::size_t(top - s) * stride; }
 T* tree(int s) { return val.data() + std::size_t(top - s) * width; }
 const T* tree(int s) const { return val.data() + std::size_t(top - s) * width; }
 [[gnu::always_inline]] static int rank(const Word* r, int i) { return int(r[i >> 6].c) + std::popcount(r[i >> 6].b & ((u64(1) << (i & 63)) - 1)); }
 static int below(const std::vector<X>& a, X x) { return int(std::lower_bound(a.begin(), a.end(), x) - a.begin()); }
 // a の順位を r に入れ、値の種類を返す。
 static std::vector<X> ranks(std::vector<X> a, std::vector<int>& r) {
  if constexpr(std::is_integral_v<X>) {
   std::vector<X> u= compress(a);
   return r.assign(a.begin(), a.end()), u;
  } else {
   std::vector<X> u= a;
   sort_unique(u), r.resize(a.size());
   for(std::size_t i= 0; i < a.size(); ++i) r[i]= below(u, a[i]);
   return u;
  }
 }
 // u[0, B) のうち [l, r) を acc に畳む。0 <= l < r <= B。
 [[gnu::always_inline]] static void part(const T* u, int l, int r, T& acc) {
  if constexpr(fixed) {
   T x= M::ti();
   for(int j= 0; j < B; ++j) x= M::op(x, (int(j >= l) & int(j < r)) ? u[j] : M::ti());
   acc= M::op(acc, x);
  } else
   for(; l < r; ++l) acc= M::op(acc, u[l]);
 }
 // u[0, B) の積。更新では、直前に 1 つ書いた組を読むので、SIMD にしない (x64 では、狭い書き込みの直後の広い読み込みが、
 // 書き込みの終わりを待つ)。u[0] から始めると、回数が B - 1 になって SIMD にならない。
 [[gnu::always_inline]] static T group(const T* u) {
  T x= u[0];
  for(int j= 1; j < B; ++j) x= M::op(x, u[j]);
  return x;
 }
 // 段 s の配列の [l, r) を acc に畳む。
 void fold(int s, int l, int r, T& acc) const {
  const T* const t= tree(s);
  for(int h= 0; l < r; ++h) {
   const T* u= t + hs[h];
   if constexpr(G == 1) {
    if(l & 1) acc= M::op(acc, u[l++]);
    if(r & 1) acc= M::op(acc, u[--r]);
    l>>= 1, r>>= 1;
   } else {
    const int p= l >> G, q= (r - 1) >> G;
    if(p == q) return part(u + (p << G), l & (B - 1), ((r - 1) & (B - 1)) + 1, acc);
    if(h == hi[s]) {
     for(; l < r; ++l) acc= M::op(acc, u[l]);
     return;
    }
    part(u + (p << G), l & (B - 1), B, acc), part(u + (q << G), 0, ((r - 1) & (B - 1)) + 1, acc);
    l= p + 1, r= q;
   }
  }
 }
 // 一番下の段の節 (順位 a から) の [c, e) のうち、順位が [l, r) のもの。
 void scan(int a, int c, int e, int l, int r, T& acc) const {
  const T* t= tree(low);
  l-= a, r-= a;
  if constexpr(fixed) {
   T x= M::ti();
   for(; c < e; ++c) {
    const T v= t[c];
    x= M::op(x, (int(l <= lo[c]) & int(lo[c] < r)) ? v : M::ti());
   }
   acc= M::op(acc, x);
  } else
   for(; c < e; ++c)
    if(l <= lo[c] && lo[c] < r) acc= M::op(acc, t[c]);
 }

public:
 Generic() {}
 Generic(const std::vector<X>& x, const std::vector<X>& y, const std::vector<T>& v): n(x.size()), ys(n), at(n), id(n), rx(n), lo(n) {
  if(!n) return;
  std::vector<int> cur, yr, nxt(n);
  xs= ranks(x, cur);
  if(std::vector<X> u= ranks(y, yr); u.size() < xs.size()) sw= true, xs.swap(u), cur.swap(yr);
  const std::vector<int> p= argsort(cur);
  for(int j= 0; j < n; ++j) nxt[j]= yr[p[j]];
  const std::vector<int> q= argsort(nxt);
  for(int j= 0; j < n; ++j) {
   const int i= id[j]= p[q[j]];
   at[i]= j, ys[j]= sw ? x[i] : y[i], rx[j]= cur[i];
  }
  cur= rx;
  const int U= xs.size();
  top= std::bit_width(unsigned(U - 1));
  // cnt[i] は順位が i 未満の点の数。段 s の節の点の数の最大から、下の段の止め所と、段の木の高さを決める。
  std::vector<int> cnt(U + 1);
  for(int c: cur) ++cnt[c + 1];
  for(int i= 0; i < U; ++i) cnt[i + 1]+= cnt[i];
  auto most= [&](int s) {
   int m= 0;
   for(int i= 0; i < U; i+= 1 << s) m= std::max(m, cnt[std::min(U, i + (1 << s))] - cnt[i]);
   return m;
  };
  while(low < top && low < 4 && most(low + 1) <= 16) ++low;
  for(int s= low; s <= top; ++s)
   for(int m= most(s) >> G; m; m>>= G) ++hi[s];
  stride= (n >> 6) + 1, w.assign(std::size_t(top - low) * stride, Word{0, 0});
  for(int h= 0, m= n; h <= hi[top]; ++h, m= (m + B - 1) >> G) hs[h]= width, width+= (m + B - 1) >> G << G;
  val.assign(std::size_t(top - low + 1) * width, M::ti());
  for(int j= 0; j < n; ++j) val[j]= v[id[j]];
  for(int s= top;; --s) {
   T* const t= tree(s);
   for(int h= 1, m= n; h <= hi[s]; ++h) {
    m= (m + B - 1) >> G;
    for(int j= 0; j < m; ++j) t[hs[h] + j]= group(t + hs[h - 1] + (j << G));
   }
   if(s == low) break;
   Word* const r= w.data() + std::size_t(top - s) * stride;
   for(int j= 0; j < n; ++j) r[j >> 6].b|= u64(~cur[j] >> (s - 1) & 1) << (j & 63);
   int c= 0;
   for(int i= 0; i < stride; ++i) r[i].c= c, c+= std::popcount(r[i].b);
   T* const u= tree(s - 1);
   for(int j= 0, l= 0, g= mid[s]= c; j < n; ++j) {
    int& k= cur[j] >> (s - 1) & 1 ? g : l;
    nxt[k]= cur[j], u[k++]= t[j];
   }
   cur.swap(nxt);
  }
  for(int j= 0; j < n; ++j) lo[j]= cur[j] & ((1 << low) - 1);
 }
 int size() const { return n; }
 // 座標 (x, y) の点の番号。同じ座標に複数あれば最小の番号。無ければ -1。
 int find(X x, X y) const {
  if(sw) std::swap(x, y);
  const int i= below(xs, x);
  if(i == int(xs.size()) || xs[i] != x) return -1;
  const auto [c, e]= std::equal_range(ys.begin(), ys.end(), y);
  const auto f= rx.begin() + (c - ys.begin()), g= rx.begin() + (e - ys.begin()), j= std::lower_bound(f, g, i);
  return j != g && *j == i ? id[j - rx.begin()] : -1;
 }
 T get(int i) const { return val[at[i]]; }
 T get(X x, X y) const {
  const int i= find(x, y);
  return i < 0 ? M::ti() : get(i);
 }
 void set(int i, T v) {
  int p[33];
  for(int s= top, j= at[i];; --s) {
   p[s]= j;
   if(s == low) break;
   const Word* r= row(s);
   const int l= rank(r, j);
   j= r[j >> 6].b >> (j & 63) & 1 ? l : mid[s] + j - l;
  }
  for(int s= top; s >= low; --s) {
   T* d= tree(s);
   int k= p[s];
   d[k]= v;
   for(int h= 1; h <= hi[s]; ++h) k>>= G, d[hs[h] + k]= group(d + hs[h - 1] + (k << G));
  }
 }
 void mul(int i, T v) { set(i, M::op(get(i), v)); }
 void set(X x, X y, T v) {
  if(const int i= find(x, y); i >= 0) set(i, v);
 }
 void mul(X x, X y, T v) {
  if(const int i= find(x, y); i >= 0) mul(i, v);
 }
 // [l, r) x [d, u) に入る点の積。空なら ti()。
 T prod(X l, X d, X r, X u) const {
  T acc= M::ti();
  if(!(l < r) || !(d < u) || !n) return acc;
  if(sw) std::swap(l, d), std::swap(r, u);
  const int L= below(xs, l), R= below(xs, r), U= xs.size();
  int c= below(ys, d), e= below(ys, u);
  // [L, R) が半分に分かれる節まで下りる。今の節は、順位が [a, a + 2^s) で、段の配列の [c, e) を見る。
  for(int s= top, a= 0; L < R && c < e; --s) {
   if(L <= a && std::min(U, a + (1 << s)) <= R) return fold(s, c, e, acc), acc;
   if(s == low) return scan(a, c, e, L, R, acc), acc;
   const int m= a + (1 << (s - 1)), lc= rank(row(s), c), le= rank(row(s), e), z= mid[s];
   if(R <= m) c= lc, e= le;
   else if(m <= L) a= m, c+= z - lc, e+= z - le;
   else {
    // 左の半分の、L から先
    int b= a, i= lc, j= le, q= s - 1;
    for(; i < j && b < L && q > low; --q) {
     const int h= b + (1 << (q - 1)), li= rank(row(q), i), lj= rank(row(q), j), z= mid[q];
     if(L < h) fold(q - 1, z + i - li, z + j - lj, acc), i= li, j= lj;
     else b= h, i+= z - li, j+= z - lj;
    }
    b < L ? scan(b, i, j, L, m, acc) : fold(q, i, j, acc);
    // 右の半分の、R の手前まで
    b= m, i= z + c - lc, j= z + e - le, q= s - 1;
    for(; i < j && R < std::min(U, b + (1 << q)) && q > low; --q) {
     const int h= b + (1 << (q - 1)), li= rank(row(q), i), lj= rank(row(q), j), z= mid[q];
     if(h < R) fold(q - 1, li, lj, acc), b= h, i+= z - li, j+= z - lj;
     else i= li, j= lj;
    }
    R < std::min(U, b + (1 << q)) ? scan(b, i, j, m, R, acc) : fold(q, i, j, acc);
    return acc;
   }
  }
  return acc;
 }
};
// 和の重みの型: 既定で作れて、+= と -= と二項の - ができる (PointAddRectangleSum が使う)。
template <class W> concept sum_weight= std::default_initializable<W> && requires(W a, const W& b) {
 a+= b;
 a-= b;
 { a - b } -> std::convertible_to<W>;
};
// monoid::Sum<W> を速い形に替える条件。浮動小数の重みは足す順が変わると端の桁が変わるので汎用の形のまま。
template <class W, class X> inline constexpr bool use_fast_sum= std::is_integral_v<X> && !std::is_same_v<X, bool> && !std::is_floating_point_v<W> && !std::is_same_v<W, bool> && sum_weight<W>;
// monoid::Sum<W> の和に特化した形。PointAddRectangleSum と同じ中身で、点の今の値と (x, y, 番号) の並びを別に持ち、
// set は v - 今の値を add で足し、find は (x, y, 番号) の並びを二分探索する。
template <class W, class X> class FastSum {
 using T= W;
 struct Entry { X x, y; int i; };
 PointAddRectangleSum<X, W> rs;
 std::vector<T> cur;     // 点の今の値
 std::vector<Entry> ord;  // 点を (x, y, 番号) の昇順に並べたもの
public:
 FastSum()= default;
 FastSum(const std::vector<X>& x, const std::vector<X>& y, const std::vector<T>& v): rs(x, y, v), cur(v), ord(x.size()) {
  const int n= int(x.size());
  for(int i= 0; i < n; ++i) ord[i]= {x[i], y[i], i};
  std::sort(ord.begin(), ord.end(), [](const Entry& a, const Entry& b) { return a.x != b.x ? a.x < b.x : a.y != b.y ? a.y < b.y : a.i < b.i; });
 }
 int size() const { return rs.size(); }
 // 座標 (x, y) の点の番号。同じ座標に複数あれば最小の番号。無ければ -1。
 int find(X x, X y) const {
  int lo= 0, hi= int(ord.size());
  while(lo < hi) {
   const int m= (lo + hi) / 2;
   if(ord[m].x < x || (ord[m].x == x && ord[m].y < y)) lo= m + 1;
   else hi= m;
  }
  return lo < int(ord.size()) && ord[lo].x == x && ord[lo].y == y ? ord[lo].i : -1;
 }
 T get(int i) const { return cur[i]; }
 T get(X x, X y) const {
  const int i= find(x, y);
  return i < 0 ? T() : get(i);
 }
 void set(int i, T v) { rs.add(i, v - cur[i]), cur[i]= v; }
 void mul(int i, T v) { rs.add(i, v), cur[i]+= v; }
 void set(X x, X y, T v) {
  if(const int i= find(x, y); i >= 0) set(i, v);
 }
 void mul(X x, X y, T v) {
  if(const int i= find(x, y); i >= 0) mul(i, v);
 }
 // [l, r) x [d, u) に入る点の値の和。空なら 0。
 T prod(X l, X d, X r, X u) const { return rs.sum(l, r, d, u); }
};
}  // namespace point_segment_tree_2d_internal
template <class M, class X= int, bool LIGHT= point_segment_tree_2d_internal::light<typename M::T>> class PointSegmentTree2D: public point_segment_tree_2d_internal::Generic<M, X, LIGHT> {
 using Base= point_segment_tree_2d_internal::Generic<M, X, LIGHT>;
public:
 using Base::Base;
};
// monoid::Sum<W> は、W と X の条件がそろえば和に特化した速い形を、そろわなければ汎用の形を使う。
template <class W, class X, bool LIGHT> class PointSegmentTree2D<monoid::Sum<W>, X, LIGHT>: public std::conditional_t<point_segment_tree_2d_internal::use_fast_sum<W, X>, point_segment_tree_2d_internal::FastSum<W, X>, point_segment_tree_2d_internal::Generic<monoid::Sum<W>, X, LIGHT>> {
 using Base= std::conditional_t<point_segment_tree_2d_internal::use_fast_sum<W, X>, point_segment_tree_2d_internal::FastSum<W, X>, point_segment_tree_2d_internal::Generic<monoid::Sum<W>, X, LIGHT>>;
public:
 using Base::Base;
};
