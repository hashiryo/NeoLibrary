#pragma once
#include <algorithm>
#include <bit>
#include <limits>
#include <type_traits>
#include <vector>
#include "neo/base/core/geo/Point.hpp"
#include "neo/base/core/util/radix_sort.hpp"
// 凸包を剥がして、各点が何層目で消えるかを返す (凸の層、onion decomposition)。凸包の辺の上にある点も、その層に入れる。O(n log n)。点はすべて異なることを前提にする。
// 点を辞書順に並べ、区間ごとの上側の凸包を持つ二分木と、下側の凸包を持つ二分木を作る。1 層ごとに根の凸包の点をまとめて消す。
//
// 凸包は、点どうしをつなぐ双方向リスト (nx と pv) で持つ。節の凸包は、左の子の凸包の先頭から橋の左端 a までと、橋の右端 b から右の子の凸包の末尾までをつないだもの。
// 節には、橋の両端と、つなぐ前の a の右隣と b の左隣だけを覚える。戻せば子の凸包が元どおりになるので、上から順に戻し、子で消し、橋を探し直して、またつなぐ。
// 左の子の点だけが減ると、新しい橋の傾きは前より大きくなり、両端は、前の端 (消えていれば、その右で消えていない最初の点) から左へ動く。右の子の点だけが減るときは逆。
// 橋の端が通り過ぎる点は、その節の凸包に新しく現れる点で、一度現れた点は消えるまで凸包に残る。だから歩く長さの合計は O(n log n) になる。
namespace convex_layers_internal {
template <class C, class W> struct Vec {
 C x, y;
 Vec operator-(const Vec& r) const { return {C(x - r.x), C(y - r.y)}; }
 friend W cross(const Vec& a, const Vec& b) { return W(a.x) * b.y - W(a.y) * b.x; }
};
template <class C, class W, bool Lower> struct HullTree {
 using V= Vec<C, W>;
 static constexpr int B= 16;  // 葉の点の数
 // 葉では、a が残っている点の bit 列、b が葉の凸包の点の bit 列。
 struct Node {
  int a= -1, b= -1;    // 橋の両端。片方の子が空なら -1
  int ra= -1, lb= -1;  // つなぐ前の、a の右隣と b の左隣
  int first= -1, last= -1;  // 残っている点の最初と最後。空なら -1
 };
 const std::vector<V>& p;
 const std::vector<int>& dead;  // 0 でなければ消えた点
 std::vector<int> nx, pv;
 std::vector<Node> node;
 // a から見た b の向きが左回りなら正。下側では逆にする。
 static W turn(const V& a, const V& b) { return Lower ? -cross(a, b) : cross(a, b); }
 HullTree(const std::vector<V>& p, const std::vector<int>& dead): p(p), dead(dead), nx(p.size(), -1), pv(p.size(), -1), node(2 * ((p.size() + B - 1) / B)) { build(0, 0, int(p.size())); }
 void leaf(Node& x, int lo, unsigned live) {
  int st[B], k= 0;
  for (unsigned m= live; m; m&= m - 1) {
   const int i= lo + std::countr_zero(m);
   while (k >= 2 && turn(p[st[k - 1]] - p[st[k - 2]], p[i] - p[st[k - 2]]) > 0) --k;
   st[k++]= i;
  }
  unsigned hull= 0;
  for (int j= 0; j < k; ++j) hull|= 1u << (st[j] - lo), pv[st[j]]= j ? st[j - 1] : -1, nx[st[j]]= j + 1 < k ? st[j + 1] : -1;
  x.a= int(live), x.b= int(hull), x.first= k ? st[0] : -1, x.last= k ? st[k - 1] : -1;
 }
 // 橋の両端を左へ動かす。通り過ぎる辺を、傾きの小さい順に見る。同じ直線の上では、a はいちばん右、b はいちばん左の点にする。
 void walk_left(int& a, int& b) const {
  for (int u= pv[a], v= pv[b];;) {
   const V d= p[b] - p[a];
   if (u >= 0 && (v < 0 || turn(p[a] - p[u], p[b] - p[v]) > 0)) {
    if (turn(p[a] - p[u], d) <= 0) return;
    a= u, u= pv[a];
   } else {
    if (v < 0 || turn(p[b] - p[v], d) < 0) return;
    b= v, v= pv[b];
   }
  }
 }
 void walk_right(int& a, int& b) const {
  for (int u= nx[a], v= nx[b];;) {
   const V d= p[b] - p[a];
   if (v >= 0 && (u < 0 || turn(p[u] - p[a], p[v] - p[b]) > 0)) {
    if (turn(p[v] - p[b], d) >= 0) return;
    b= v, v= nx[b];
   } else {
    if (u < 0 || turn(p[u] - p[a], d) > 0) return;
    a= u, u= nx[a];
   }
  }
 }
 void close(Node& x, int l, int r, int a, int b) {
  x.a= a, x.b= b;
  if (a >= 0) x.ra= nx[a], x.lb= pv[b], nx[a]= b, pv[b]= a;
  x.first= node[l].first >= 0 ? node[l].first : node[r].first, x.last= node[r].last >= 0 ? node[r].last : node[l].last;
 }
 static int half(int lo, int hi) { return (hi - lo + B - 1) / B / 2; }  // 左の子の葉の数
 void build(int t, int lo, int hi) {
  if (hi - lo <= B) return leaf(node[t], lo, (1u << (hi - lo)) - 1);
  const int h= half(lo, hi), m= lo + h * B, l= t + 1, r= t + 2 * h;
  build(l, lo, m), build(r, m, hi);
  int a= node[l].first, b= node[r].first;
  walk_right(a, b), close(node[t], l, r, a, b);
 }
 // 昇順の番号 [i, j) の点を消す。
 void erase(int t, int lo, int hi, const int* i, const int* j) {
  Node& x= node[t];
  if (hi - lo <= B) {
   unsigned m= 0;
   for (; i < j; ++i) m|= 1u << (*i - lo);
   x.a&= int(~m);
   if (unsigned(x.b) & m) leaf(x, lo, unsigned(x.a));
   return;
  }
  const int h= half(lo, hi), m= lo + h * B, l= t + 1, r= t + 2 * h;
  const int* const k= std::lower_bound(i, j, m);
  int a= x.a, b= x.b;
  if (a >= 0) nx[a]= x.ra, pv[b]= x.lb;
  if (i < k) {
   int s= a;
   while (s >= 0 && dead[s]) s= nx[s];
   erase(l, lo, m, i, k);
   if (s != a) {
    if (node[l].first < 0) a= b= -1;
    else a= s < 0 ? node[l].last : s, walk_left(a, b);
   }
  }
  if (k < j) {
   int s= b;
   while (s >= 0 && dead[s]) s= pv[s];
   erase(r, m, hi, k, j);
   if (s != b) {
    if (node[r].first < 0) a= b= -1;
    else b= s < 0 ? node[r].first : s, walk_right(a, b);
   }
  }
  close(x, l, r, a, b);
 }
 void erase(const std::vector<int>& v) { erase(0, 0, int(p.size()), v.data(), v.data() + v.size()); }
};
// p は辞書順。
template <class C, class W> std::vector<int> solve(const std::vector<Vec<C, W>>& p) {
 const int n= int(p.size());
 std::vector<int> layer(n), v, w;
 HullTree<C, W, false> up(p, layer);
 HullTree<C, W, true> down(p, layer);
 for (int k= 1; up.node[0].first >= 0; ++k) {
  // 上側と下側の凸包を、番号の順に合わせる。
  v.clear();
  for (int i= up.node[0].first, j= i; i >= 0 || j >= 0;) {
   const bool a= j < 0 || (i >= 0 && i <= j), b= i < 0 || (j >= 0 && j <= i);
   v.push_back(a ? i : j);
   if (a) i= up.nx[i];
   if (b) j= down.nx[j];
  }
  for (int i : v) layer[i]= k;
  up.erase(v), down.erase(v);
 }
 return layer;
}
}
// ps はすべて異なる点。返り値の i 番目は、ps[i] が消える層 (1 始まり)。
template <class K> std::vector<int> convex_layers(const std::vector<Point<K>>& ps) {
 namespace in= convex_layers_internal;
 const int n= int(ps.size());
 std::vector<int> ans(n);
 if (!n) return ans;
 const auto run= [&]<class C, class W>(C, W, const auto& shift) {
  struct Item {
   in::Vec<C, W> v;
   int id;
  };
  std::vector<Item> a(n);
  for (int i= 0; i < n; ++i) a[i]= {{C(shift(ps[i].x, 0)), C(shift(ps[i].y, 1))}, i};
  if constexpr (std::is_integral_v<C>) radix_sort(a, [](const Item& e) { return e.v.y; }), radix_sort(a, [](const Item& e) { return e.v.x; });
  else std::sort(a.begin(), a.end(), [](const Item& s, const Item& t) { return s.v.x != t.v.x ? s.v.x < t.v.x : s.v.y < t.v.y; });
  std::vector<in::Vec<C, W>> p(n);
  for (int i= 0; i < n; ++i) p[i]= a[i].v;
  const auto layer= in::solve(p);
  for (int i= 0; i < n; ++i) ans[a[i].id]= layer[i];
 };
 if constexpr (std::is_integral_v<K>) {
  // 幅と高さが 2^30 以下なら、最小値を引いて 32 bit の座標と 64 bit の外積で計算する。
  K lo[2]= {ps[0].x, ps[0].y}, hi[2]= {ps[0].x, ps[0].y};
  for (const auto& p : ps) lo[0]= std::min(lo[0], p.x), hi[0]= std::max(hi[0], p.x), lo[1]= std::min(lo[1], p.y), hi[1]= std::max(hi[1], p.y);
  using u64= unsigned long long;
  if (std::max(u64(hi[0]) - u64(lo[0]), u64(hi[1]) - u64(lo[1])) <= 1u << 30) {
   run(int(), (long long)0, [&](K v, int k) { return u64(v) - u64(lo[k]); });
   return ans;
  }
 }
 run(K(), wide_t<K>(), [](K v, int) { return v; });
 return ans;
}
