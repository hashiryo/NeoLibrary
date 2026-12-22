#pragma once
// 点 x_0, ..., x_{n-1} の部分積木。多点評価と補間 (multipoint.hpp)、Newton 基底との行き来 (newton_basis.hpp)、部分分数分解 (partial_fraction.hpp) が使う。
// 節は点の区間で、反転した多項式 P* = Π (1 - x_i t) を持つ。根の列を葉まで降ろす down と、葉の値を根までまとめる up があり、点が a 個の左の子と b 個の右の子に対する計算が 2 通りずつある。
//   down<false>: 左の子 = (v P_R*) の [b, a + b) 次、右の子 = (v P_L*) の [a, a + b) 次。根が rev(f) / P* の先頭 n 項なら、葉は f(x_i) になる (deg f < n)。
//   down<true>:  左の子は同じ、右の子 = v の [0, b) 次。根が同じなら、葉は Newton 基底 Π_{j<i} (X - x_j) の係数になる。
//   up<false>:   G = G_L P_R* + G_R P_L*。根は Σ_i w_i Π_{j≠i} (1 - x_j t) になる。
//   up<true>:    G = t^b G_L + G_R P_L*。down<true> の逆で、根は rev(f) になる。
// 核が変換の口を持ち (convolve.hpp の has_transform)、点が少なくなければ、LaneTree で回す。点を核の LANES 組に分けて並べ、LANES 本の木を同時に回し、上の log2(LANES) 段だけを並べない木にする。
// 節の多項式は変換で持ち、親の長さの変換と、子のブロックの変換を、核の doubling と halving で作る。そうでなければ、範囲の積だけの PlainTree で回す。
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <optional>
#include <type_traits>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/ntt_tree.hpp"
#include "neo/base/core/poly/elementwise.hpp"
#include "neo/base/core/util/alloc.hpp"

namespace point_tree_internal {
using std::size_t;
template <class K> using Buffer= std::vector<K, alloc_internal::AllocNoInit<K>>;

// 範囲の積だけで回す木。区間は半分に分け、節の多項式は係数で持つ。
template <class Conv, class K> struct PlainTree {
 int n;
 std::vector<K> p;
 // 深さ d で、左端の点が l の節の P*。点が len 個の節に 2 len 個ずつ取る。
 K* node(int d, int l) { return p.data() + 2 * (size_t(n) * d + l); }
 const K* node(int d, int l) const { return p.data() + 2 * (size_t(n) * d + l); }
 PlainTree(const std::vector<K>& x): n(int(x.size())), p(size_t(2 * n) * (n > 1 ? 33 - __builtin_clz(unsigned(n - 1)) : 1)) { build(0, 0, n, x); }
 void build(int d, int l, int len, const std::vector<K>& x) {
  K* q= node(d, l);
  q[0]= K(1);
  if (len == 1) return q[1]= -x[l], void();
  const int a= len / 2, b= len - a;
  build(d + 1, l, a, x), build(d + 1, l + a, b, x);
  const K *u= node(d + 1, l), *v= node(d + 1, l + a);
  convolve_range<Conv>(u, a + 1, v, b + 1, 1, len, q + 1), q[len]= u[a] * v[b];  // 両端は分かっているので、len 項に収める
 }
 std::vector<K> poly() const { return std::vector<K>(p.begin(), p.begin() + n + 1); }
 template <bool NEWTON> void down(std::vector<K>& v) const {
  std::vector<K> t(n);
  down<NEWTON>(0, 0, n, v.data(), t.data());
 }
 template <bool NEWTON> void down(int d, int l, int len, K* v, K* t) const {
  if (len == 1) return;
  const int a= len / 2, b= len - a;
  convolve_range<Conv>(v, len, node(d + 1, l + a), b + 1, b, len, t);
  if constexpr (NEWTON) std::copy(v, v + b, t + a);
  else convolve_range<Conv>(v, len, node(d + 1, l), a + 1, a, len, t + a);
  std::copy(t, t + len, v), down<NEWTON>(d + 1, l, a, v, t), down<NEWTON>(d + 1, l + a, b, v + a, t);
 }
 template <bool NEWTON> void up(std::vector<K>& v) const {
  std::vector<K> t(2 * n);
  up<NEWTON>(0, 0, n, v.data(), t.data());
 }
 template <bool NEWTON> void up(int d, int l, int len, K* v, K* t) const {
  if (len == 1) return;
  const int a= len / 2, b= len - a;
  up<NEWTON>(d + 1, l, a, v, t), up<NEWTON>(d + 1, l + a, b, v + a, t);
  convolve_range<Conv>(v + a, b, node(d + 1, l), a + 1, 0, len, t);
  if constexpr (NEWTON) std::fill(t + len, t + len + b, K()), std::copy(v, v + a, t + len + b);
  else convolve_range<Conv>(v, a, node(d + 1, l + a), b + 1, 0, len, t + len);
  for (int k= 0; k < len; ++k) v[k]= t[k] + t[len + k];
 }
};

// 木の配列を順に切り出す、1 本の領域。
// 配列ごとに確保すると、小さい配列は 4 KB のページに、1 MB の配列は 2 MB の huge page 1 枚に載り、初めて触る費用が、計算と同じくらいになる。
template <class K> class Pool {
 Buffer<K> mem;
 size_t used= 0;
public:
 static size_t round(size_t n) { return (n + 15) & ~size_t(15); }
 explicit Pool(size_t n): mem(n) {}
 K* take(size_t n) {
  K* p= mem.data() + used;
  return used+= round(n), assert(used <= mem.size()), p;
 }
};

// 大きさ s 2^j の節が m 2^{-j} 個ずつ並ぶ木。W 本を並べて同時に回す。節は P* の長さ s 2^{j+1} の変換を持つ。
// 点の無い葉は点 0 とみなす。P* は 1 のまま変わらないので、どの節もちょうど大きさの次数と考えてよく、降ろす積の窓は上半分になり、まとめる積は折り返さない。
// 大きさ s の節の中は Leaf が受け持つ。poly(i, c) は節 i の P* の係数 s + 1 個を書き、down<NEWTON>(i, v) は降りてきた列 s 個を受け取り、up<NEWTON>(i, g) はまとめた列 s 個を書く。
template <class Kern, int W, class K> struct Levels {
 using Tr= NttTree<Kern>;
 struct Lead {
  K v[W];  // いちばん上の次数の係数
 };
 int s, m, top= 0;
 K* tr[32];  // 大きさごとの、節の変換の列
 K* c;       // 根の P* の係数 (大きさ + 1 個)
 Levels(int s, int m): s(s), m(m) {
  while (m > 1 << top) ++top;
 }
 // 使う領域の大きさ。
 size_t room() const {
  size_t n= Pool<K>::round(size_t(W) * (size() + 1));
  for (int j= 0; j < top; ++j) n+= Pool<K>::round(width(j));
  return n;
 }
 template <class Leaf> void init(Pool<K>& pool, const Leaf& leaf) {
  for (int j= 0; j < top; ++j) tr[j]= pool.take(width(j));
  c= pool.take(size_t(W) * (size() + 1));
  if (top == 0) leaf.poly(0, c);
  else {
   const Lead r= build(top, 0, leaf);
   for (int t= 0; t < W; ++t) c[W * size() + t]= r.v[t], c[t]-= r.v[t];
  }
 }
 int size() const { return s << top; }
 int count(int j) const { return (m + (1 << j) - 1) >> j; }  // 点のある節の数
 size_t width(int j) const { return size_t(2 * W * (s << j)) * ((count(j) + 1) & ~1); }
 K* node(int j, int i) const { return tr[j] + size_t(2 * W * (s << j)) * i; }
 // 節 (j, i) の変換を作り、いちばん上の係数を返す。根だけは、それが t^0 に折り返したままの係数を c に残す。
 template <class Leaf> Lead build(int j, int i, const Leaf& leaf) {
  const int l= W * (s << j);
  Lead r;
  if (j == 0) {
   K *a= node(0, i), *b= a + l;
   leaf.poly(i, a), std::copy(b, b + W, r.v), std::copy(a, a + l, b);
   for (int t= 0; t < W; ++t) a[t]+= r.v[t], b[t]-= r.v[t];
   return Kern::forward(a, l), Tr::forward_upper(b, b, l), r;
  }
  r= build(j - 1, 2 * i, leaf);
  K* b= node(j - 1, 2 * i + 1);
  if (2 * i + 1 < count(j - 1)) {
   const Lead t= build(j - 1, 2 * i + 1, leaf);
   for (int k= 0; k < W; ++k) r.v[k]*= t.v[k];
  } else std::fill(b, b + W, K(1)), std::fill(b + W, b + l, K()), std::fill(r.v, r.v + W, K()), Kern::forward(b, l);
  Tr::template mul<W>(c, node(j - 1, 2 * i), b, l);
  if (j == top) Kern::inverse(c, l);
  else Tr::template doubling<W>(node(j, i), c, l, r.v);
  return r;
 }
 // 根の列 v を降ろす。v は壊れる。w は v と同じ広さの作業の配列。
 template <bool NEWTON, class Leaf> void down(K* v, K* w, const Leaf& leaf) const {
  if (!NEWTON && top) Kern::forward(v, W * size());
  down<NEWTON>(top, 0, v, w, leaf);
 }
 // v は、NEWTON なら係数、そうでなければ変換 (葉では係数)。
 template <bool NEWTON, class Leaf> void down(int j, int i, K* v, K* w, const Leaf& leaf) const {
  if (j == 0) return leaf.template down<NEWTON>(i, v);
  const int l= W * (s << j), h= l / 2;
  if constexpr (NEWTON) {
   std::copy(v, v + l, w), Kern::forward(w, l), Tr::template mul<W>(w, w, node(j - 1, 2 * i + 1), l), Kern::inverse(w, l);
   std::copy(v, v + h, v + h), std::copy(w + h, w + l, v);
   down<true>(j - 1, 2 * i, v, w, leaf), down<true>(j - 1, 2 * i + 1, v + h, w, leaf);
  } else
   for (int q= 2 * i; q < std::min(2 * i + 2, count(j - 1)); ++q) {
    Tr::template mul<W>(w, v, node(j - 1, q ^ 1), l);
    if (j == 1) Kern::inverse(w, l), leaf.template down<false>(q, w + h);
    else Tr::halving(w, w, h), down<false>(j - 1, q, w, w + h, leaf);
   }
 }
 // 根の列を g に作る。w は g の 2 倍の広さの作業の配列。
 template <bool NEWTON, class Leaf> void up(K* g, K* w, const Leaf& leaf) const {
  up<NEWTON>(top, 0, g, w, leaf);
  if (!NEWTON && top) Kern::inverse(g, W * size());
 }
 // g は、NEWTON なら係数、そうでなければ積の結果の変換 (葉では係数)。
 template <bool NEWTON, class Leaf> void up(int j, int i, K* g, K* w, const Leaf& leaf) const {
  if (j == 0) return leaf.template up<NEWTON>(i, g);
  const int l= W * (s << j), h= l / 2;
  if constexpr (NEWTON) {
   up<true>(j - 1, 2 * i + 1, g, w, leaf), up<true>(j - 1, 2 * i, g + h, w, leaf);
   std::copy(g, g + h, w), Kern::forward(w, l, h), Tr::template mul<W>(w, w, node(j - 1, 2 * i), l), Kern::inverse(w, l);
   std::copy(w, w + h, g), add_sub<Kern::LANES == 8>(g + h, l - h, g + h, w + h, nullptr);
  } else {
   grow(j - 1, 2 * i, g, w, leaf), Tr::template mul<W>(g, g, node(j - 1, 2 * i + 1), l);
   if (2 * i + 1 < count(j - 1)) grow(j - 1, 2 * i + 1, w, w + l, leaf), Tr::template mul<W, true>(g, w, node(j - 1, 2 * i), l);
  }
 }
 // 節 (j, i) の列の、親の長さの変換を g に作る。
 template <class Leaf> void grow(int j, int i, K* g, K* w, const Leaf& leaf) const {
  const int l= W * (s << j);
  if (j == 0) leaf.template up<false>(i, g), Kern::forward(g, 2 * l, l);
  else up<false>(j, i, g + l, w, leaf), Tr::template doubling<W>(g, g + l, l);
 }
};

// LANES 組の木の葉。点を LANES 個ずつの組にし、組 s 個を 1 つの節にする。節の中は学校式で回す。
// 節の中の部分積は覚えず、使うたびに作り直す。255 ベクトルでキャッシュに収まるので、全部の節の分を覚えて読み直すより軽い。
template <class Kern, class K> struct Points {
 using Tr= NttTree<Kern>;
 static constexpr int W= Kern::LANES, MAX= 32, TREE= W * 255;
 int s= 1, m, lg= 0;  // 節の大きさ (組の数) と、節の数と、log2(s)
 K *neg, *val;        // 点の値に -1 を掛けたものと、葉の値
 explicit Points(int n) {  // n は組の数
  while (s < MAX && s < n) s*= 2, ++lg;
  m= (n + s - 1) / s;
 }
 int size() const { return W * s * m; }
 // at(i) は、並びの i 番目に置く点の番号 (点の数以上なら点 0)。
 template <class F> void init(Pool<K>& pool, const std::vector<K>& x, const F& at) {
  neg= pool.take(size()), val= pool.take(size());
  for (int i= 0; i < size(); ++i) {
   const size_t q= at(i);
   neg[i]= q < x.size() ? -x[q] : K();
  }
 }
 // 部分積の列 a の中で、大きさ 2^q の k 番目の P* が始まる所。
 template <class T> T* poly(T* a, int q, int k) const { return a + W * (s * q + 2 * s - (2 * s >> q) + k * ((1 << q) + 1)); }
 // 節 i の中の、大きさ 1, 2, ..., 2^top の P* を a に並べる。
 void build(int i, K* a, int top) const {
  const K* x= neg + size_t(W) * s * i;
  for (int k= 0; k < s; ++k) std::fill_n(a + 2 * W * k, W, K(1)), std::copy_n(x + W * k, W, a + W * (2 * k + 1));
  for (int q= 0; q < top; ++q)
   for (int d= 1 << q, k= 0; 2 * d * k < s; ++k) Tr::template range<W>(poly(a, q, 2 * k), d + 1, poly(a, q, 2 * k + 1), d + 1, 0, 2 * d + 1, poly(a, q + 1, k));
 }
 void poly(int i, K* c) const {
  alignas(32) K a[TREE];
  build(i, a, lg), std::copy_n(poly(a, lg, 0), W * (s + 1), c);
 }
 template <bool NEWTON> void down(int i, const K* v) const {
  alignas(32) K a[TREE], buf[2][MAX * W];
  build(i, a, lg - 1), std::copy(v, v + s * W, buf[0]);
  int z= 0;
  for (int q= lg; q--; z^= 1)
   for (int d= 1 << q, k= 0; k * d < s; ++k) {
    const K* u= buf[z] + W * d * (k & ~1);
    K* o= buf[z ^ 1] + W * d * k;
    if (NEWTON && (k & 1)) std::copy(u, u + W * d, o);
    else Tr::template range<W>(u, 2 * d, poly(a, q, k ^ 1), d + 1, d, 2 * d, o);
   }
  std::copy(buf[z], buf[z] + s * W, val + size_t(W) * s * i);
 }
 template <bool NEWTON> void up(int i, K* g) const {
  alignas(32) K a[TREE], buf[2][MAX * W], t[MAX * W];
  build(i, a, lg - 1), std::copy_n(val + size_t(W) * s * i, s * W, buf[0]);
  int z= 0;
  for (int q= 0; q < lg; ++q, z^= 1)
   for (int d= 1 << q, k= 0; k * d < s; k+= 2) {
    const K *u= buf[z] + W * d * k, *v= u + W * d;
    K* o= buf[z ^ 1] + W * d * k;
    Tr::template range<W>(v, d, poly(a, q, k), d + 1, 0, 2 * d, o);
    if constexpr (NEWTON) add_sub<W == 8>(o + W * d, W * d, o + W * d, u, nullptr);
    else Tr::template range<W>(u, d, poly(a, q, k + 1), d + 1, 0, 2 * d, t), add_sub<W == 8>(o, 2 * W * d, o, t, nullptr);
   }
  std::copy(buf[z], buf[z] + s * W, g);
 }
};
// 並べない木の葉。葉 i は、LANES 組の木のレーン i の根。
template <int W, class K> struct Roots {
 int s;
 const K* p;  // 根の P* の係数
 K* v;        // 根の列
 void poly(int i, K* c) const {
  for (int j= 0; j <= s; ++j) c[j]= p[size_t(W) * j + i];
 }
 template <bool> void down(int i, const K* b) const {
  for (int j= 0; j < s; ++j) v[size_t(W) * j + i]= b[j];
 }
 template <bool> void up(int i, K* g) const {
  for (int j= 0; j < s; ++j) g[j]= v[size_t(W) * j + i];
 }
};
// 点が LANES 組に分かれた木。ordered なら、続いた点を同じレーンに置く (Newton 基底は点の順に意味がある)。そのとき、組の数は 2 の冪にそろえる。
template <class Kern, class K> struct LaneTree {
 static constexpr int W= Kern::LANES;
 int n, h;      // 点の数、1 レーンの点の数
 bool ordered;
 Points<Kern, K> pts;
 Levels<Kern, W, K> low;
 Levels<Kern, 1, K> high;
 int size;      // 点の無い所も入れた、根の大きさ
 Pool<K> pool;
 K *root, *block, *w;
 static int slots(int n, bool ordered) {
  int h= (n + W - 1) / W;
  while (ordered && (h & (h - 1))) h+= h & -h;
  return h;
 }
 int at(int i) const { return ordered ? i % W * h + i / W : i; }
 LaneTree(const std::vector<K>& x, bool ordered): n(int(x.size())), h(slots(n, ordered)), ordered(ordered), pts(h), low(pts.s, pts.m), high(low.size(), W), size(W * low.size()),
   pool(2 * Pool<K>::round(pts.size()) + low.room() + high.room() + 4 * Pool<K>::round(size)) {
  pts.init(pool, x, [&](int i) { return at(i); }), low.init(pool, pts);
  root= pool.take(size), block= pool.take(size), w= pool.take(2 * size_t(size)), high.init(pool, roots());
 }
 LaneTree(const LaneTree&)= delete;  // 中の配列は pool を指している
 Roots<W, K> roots() const { return {low.size(), low.c, block}; }
 std::vector<K> poly() const { return std::vector<K>(high.c, high.c + n + 1); }
 template <bool NEWTON> void down(std::vector<K>& v) const {
  std::fill(root, root + size - n, K()), std::copy(v.begin(), v.end(), root + size - n);
  high.template down<NEWTON>(root, w, roots()), low.template down<NEWTON>(block, w, pts);
  for (int i= 0; i < pts.size(); ++i)
   if (const int q= at(i); q < n) v[q]= pts.val[i];
 }
 template <bool NEWTON> void up(std::vector<K>& v) const {
  for (int i= 0; i < pts.size(); ++i) {
   const int q= at(i);
   pts.val[i]= q < n ? v[q] : K();
  }
  low.template up<NEWTON>(block, w, pts), high.template up<NEWTON>(root, w, roots());
  std::copy_n(NEWTON ? root + size - n : root, n, v.begin());
 }
};

// 2 つの木のどちらかを選ぶ。点は 1 個以上。
template <class Conv, class K> class PointTree {
 using Kern= kernel_t<Conv, K>;
 static constexpr bool TRANS= convolve_internal::has_transform<Kern, K>;
 struct None {};
 std::conditional_t<TRANS, std::optional<LaneTree<Kern, K>>, None> lane;
 std::optional<PlainTree<Conv, K>> plain;
 template <class F> auto visit(const F& f) const {
  if constexpr (TRANS)
   if (lane) return f(*lane);
  return f(*plain);
 }
public:
 PointTree(const std::vector<K>& x, bool ordered= false) {
  bool lanes= false;
  if constexpr (TRANS)
   if (lanes= x.size() > 64 && 2 * x.size() <= ((K::mod() - 1) & -(K::mod() - 1)); lanes) lane.emplace(x, ordered);
  if (!lanes) plain.emplace(x);
 }
 std::vector<K> poly() const {
  return visit([](const auto& t) { return t.poly(); });
 }
 template <bool NEWTON> void down(std::vector<K>& v) const {
  visit([&](const auto& t) { t.template down<NEWTON>(v); });
 }
 template <bool NEWTON> void up(std::vector<K>& v) const {
  visit([&](const auto& t) { t.template up<NEWTON>(v); });
 }
};
}  // namespace point_tree_internal
