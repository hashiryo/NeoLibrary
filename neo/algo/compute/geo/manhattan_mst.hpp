#pragma once
#include <algorithm>
#include <bit>
#include <cstddef>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/geo/Point.hpp"
#include "neo/base/core/util/radix_sort.hpp"
// マンハッタン距離の MST。各点から 45 度ずつの 8 方向のそれぞれでいちばん近い点への辺だけを候補にすれば足り、向かい合う方向は片方でよいので 4 方向を調べる。
// 点を x + y (または x - y) の昇順に見ると、ある方向でいちばん近い点は、その方向の中で初めて現れる点になる。相手の決まっていない点を、y (または x) の順位の集合に持つ。
// 集合の中では x - y (または x + y) も順位に沿って単調なので、新しい点を相手にする点は、新しい点の順位のすぐ下に続けて並ぶ。相手が決まった点は集合から除く。
// 候補の辺は多くて 4n 本で、Kruskal で繋ぐ。全体は O(n log n)。
namespace manhattan_mst_internal {
template <class U> struct Item {
 U key;
 int id;
};
template <class U> struct Edge {
 U w;
 int u, v;
};
// s の昇順に並べた点。t はもう片方の対角線の座標、x と y は順位。
template <class U> struct Node {
 U s, t;
 int x, y, id;
};
template <class T, class F> void sort_by(std::vector<T>& a, F key) {
 if constexpr (std::is_integral_v<std::decay_t<decltype(key(a[0]))>>) radix_sort(a, key);
 else std::stable_sort(a.begin(), a.end(), [&](const T& x, const T& y) { return key(x) < key(y); });
}
template <class U> std::vector<Item<U>> sorted(const std::vector<U>& key) {
 std::vector<Item<U>> a(key.size());
 for (std::size_t i= 0; i < a.size(); ++i) a[i]= {key[i], int(i)};
 sort_by(a, [](const Item<U>& e) { return e.key; });
 return a;
}
// それぞれの値より小さい値の種類の数。
template <class U> std::vector<int> ranks(const std::vector<U>& key) {
 const auto a= sorted(key);
 std::vector<int> r(a.size());
 for (std::size_t i= 0, k= 0; i < a.size(); ++i) k+= i && a[i - 1].key != a[i].key, r[a[i].id]= int(k);
 return r;
}
// 0 以上 n 未満の整数の集合。64 個ずつまとめた 3 段の bitset で、いちばん上の段だけは語を順に見る。
struct Ranks {
 using u64= unsigned long long;
 std::vector<u64> a, b, c;
 explicit Ranks(int n): a(n / 64 + 1), b(n / 4096 + 1), c(n / 262144 + 1) {}
 static int high(u64 x) { return 63 - std::countl_zero(x); }
 // i より小さい要素で最大のもの。無ければ -1。
 int below(int i) const {
  int w= i >> 6;
  u64 x= a[w] & ~(~u64(0) << (i & 63));
  if (!x) {
   int v= w >> 6;
   u64 y= b[v] & ~(~u64(0) << (w & 63));
   if (!y) {
    int g= v >> 6;
    u64 z= c[g] & ~(~u64(0) << (v & 63));
    while (!z && g) z= c[--g];
    if (!z) return -1;
    v= g * 64 + high(z), y= b[v];
   }
   w= v * 64 + high(y), x= a[w];
  }
  return w * 64 + high(x);
 }
 void insert(int i) { a[i >> 6]|= u64(1) << (i & 63), b[i >> 12]|= u64(1) << (i >> 6 & 63), c[i >> 18]|= u64(1) << (i >> 12 & 63); }
 void erase(int i) {
  if (!(a[i >> 6]&= ~(u64(1) << (i & 63))))
   if (!(b[i >> 12]&= ~(u64(1) << (i >> 6 & 63)))) c[i >> 18]&= ~(u64(1) << (i >> 12 & 63));
 }
};
// 1 つの方向の候補の辺を足す。順位が自分以下で、t が自分以下 (Up が偽なら以上) の点に、自分から辺を張る。
template <bool Up, class U> void sweep(const std::vector<Node<U>>& p, int Node<U>::*rank, std::vector<Edge<U>>& es) {
 const int n= int(p.size());
 Ranks set(n + 1);
 std::vector<int> at(n);  // その順位の点の、p の中の位置
 for (int i= 0; i < n; ++i) {
  const Node<U>& e= p[i];
  const int r= e.*rank;
  for (int q= r + 1; (q= set.below(q)) >= 0; set.erase(q)) {
   const Node<U>& f= p[at[q]];
   if (Up ? f.t > e.t : f.t < e.t) break;
   es.push_back({U(e.s - f.s), e.id, f.id});
  }
  set.insert(r), at[r]= i;
 }
}
// 辺を重みの軽い順に見て、MST に入る辺を take に渡す。
// 重みの上の桁で粗く分けてから、軽いほうから STEP 回に分けて見る。回の初めに、どの点からも成分の代表を直に引けるようにして、両端の成分が違う辺だけを残して並べる。
template <class U, class F> void kruskal(int n, std::vector<Edge<U>>& es, F take) {
 std::vector<int> p(n);  // 親。成分の中で番号がいちばん小さい点が代表なので、親の番号は自分以下
 std::iota(p.begin(), p.end(), 0);
 const auto root= [&](int x) {
  while (p[x] != x) x= p[x]= p[p[x]];
  return x;
 };
 int rest= n - 1;
 const auto link= [&](std::vector<Edge<U>>& v) {
  sort_by(v, [](const Edge<U>& e) { return e.w; });
  for (const Edge<U>& e : v)
   if (const int x= root(e.u), y= root(e.v); x != y) p[std::max(x, y)]= std::min(x, y), take(e), --rest;
 };
 if constexpr (!std::is_integral_v<U>) return link(es);
 else {
  constexpr int STEP= 8;
  // 先頭の bit の位置と、続く 6 bit。重みの大小と同じ順になる。
  const auto top= [](U w) {
   const int b= std::max(int(std::bit_width(w)) - 7, 0);
   return b * 64 + int(w >> b);
  };
  std::vector<int> at(64 * 60 + 1);
  for (const Edge<U>& e : es) ++at[top(e.w) + 1];
  for (std::size_t i= 1; i < at.size(); ++i) at[i]+= at[i - 1];
  const std::vector<int> end(at.begin() + 1, at.end());
  std::vector<Edge<U>> a(es.size()), v;
  for (const Edge<U>& e : es) a[at[top(e.w)]++]= e;
  for (int k= 1, l= 0, r; k <= STEP && rest; ++k, l= r) {
   r= *std::lower_bound(end.begin(), end.end(), int((long long)a.size() * k * k / (STEP * STEP)));
   for (int i= 0; i < n; ++i) p[i]= p[p[i]];
   v.resize(r - l);
   std::size_t c= 0;
   for (int i= l; i < r; ++i) v[c]= a[i], c+= p[a[i].u] != p[a[i].v];
   v.resize(c), link(v);
  }
 }
}
// top は top - y が負にならない定数。
template <class U, class F> void solve(const std::vector<U>& x, const std::vector<U>& y, U top, F take) {
 const int n= int(x.size());
 std::vector<U> s(n), t(n);
 for (int i= 0; i < n; ++i) s[i]= x[i] + y[i], t[i]= x[i] + (top - y[i]);
 const std::vector<int> rx= ranks(x), ry= ranks(y);
 std::vector<Edge<U>> es;
 es.reserve(4 * std::size_t(n));
 std::vector<Node<U>> p(n);
 const auto both= [&] { sweep<true>(p, &Node<U>::y, es), sweep<false>(p, &Node<U>::x, es); };
 auto q= sorted(s);
 for (int i= 0; i < n; ++i) p[i]= {q[i].key, t[q[i].id], rx[q[i].id], ry[q[i].id], q[i].id};
 both();
 q= sorted(t);
 for (int i= 0; i < n; ++i) p[i]= {q[i].key, s[q[i].id], rx[q[i].id], n - 1 - ry[q[i].id], q[i].id};
 both();
 kruskal(n, es, take);
}
}
template <class K> struct ManhattanMst {
 wide_t<K> weight= 0;
 std::vector<std::pair<int, int>> edges;
};
template <class K> ManhattanMst<K> manhattan_mst(const std::vector<Point<K>>& ps) {
 const int n= int(ps.size());
 ManhattanMst<K> res;
 if (n < 2) return res;
 res.edges.reserve(n - 1);
 const auto run= [&]<class U>(U top, auto shift) {
  std::vector<U> x(n), y(n);
  for (int i= 0; i < n; ++i) x[i]= U(shift(ps[i].x, 0)), y[i]= U(shift(ps[i].y, 1));
  manhattan_mst_internal::solve(x, y, top, [&](const auto& e) { res.weight+= e.w, res.edges.emplace_back(e.u, e.v); });
 };
 if constexpr (std::is_integral_v<K>) {
  // 最小値を引いて 0 以上にする。幅と高さの和が 32 bit に収まれば、32 bit で計算する。
  using u64= unsigned long long;
  K lo[2]= {ps[0].x, ps[0].y}, hi[2]= {ps[0].x, ps[0].y};
  for (const auto& p : ps) lo[0]= std::min(lo[0], p.x), hi[0]= std::max(hi[0], p.x), lo[1]= std::min(lo[1], p.y), hi[1]= std::max(hi[1], p.y);
  const u64 w= u64(hi[0]) - u64(lo[0]), h= u64(hi[1]) - u64(lo[1]);
  const auto shift= [&](K v, int k) { return u64(v) - u64(lo[k]); };
  if ((w + h) >> 32) run(h, shift);
  else run(unsigned(h), shift);
 } else run(K(0), [](K v, int) { return v; });
 return res;
}
