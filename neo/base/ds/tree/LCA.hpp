#pragma once
#include <cassert>
#include <utility>
#include <vector>
#include "neo/base/ds/range/RangeMin.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 今の提出が HeavyLightDecomposition と書いても組めるように、旧い名前の別名も見せる。
#include "neo/base/ds/tree/HeavyLightDecomposition.hpp"
// 木の lca を O(1) で答える。Tree の位置 (行きがけ順) で、位置 i の頂点の親の位置を A[i] に並べ、区間最小
// (RangeMin) を載せる。u と v の位置を x < y とすると、A[x + 1, y] の最小の位置の頂点が lca になる。u が v の祖先なら u の
// 位置が、そうでなければ lca から v へ向かう子の親として lca の位置が範囲に現れ、範囲の頂点はどれも lca の真の子孫なので、
// 親の位置が lca より前に行くことはない。表は N = 5 * 10^5 で 8 MB ほど。Tree の lca は鎖を上がる O(log N) で、二分木のような
// 形では 3.8 倍ほど遅く、一直線に近い木ではこちらより速い (記録は algo-notes の notes/rmq.md と notes/tree-queries.md)。
// 同じ木の 2 頂点だけを受ける (森の別の木の 2 頂点は assert で止める)。
class LCA {
 std::vector<int> pos_, vert_;
 std::vector<int> rt_;  // 位置 → その位置の頂点が属する木の根の位置 (同じ木かの検査だけに使う)
 RangeMin rm_;
 // 位置 i の頂点の親の位置。Tree の位置では、鎖の先頭でない頂点の親はすぐ前の位置、鎖の先頭の親は鎖の組の上位 32 bit にある。
 // 位置の順に鎖の組を読むだけで作れる。根は自分の位置 (使われない)。
 static std::vector<unsigned> parents(const Tree& h) {
  const int n= h.n;
  std::vector<unsigned> a(n);
  for(int i= 0; i < n; ++i) {
   const auto c= h.ch_[i];
   const int hd= hld_internal::head_of(c), up= hld_internal::up_of(c);
   a[i]= unsigned(hd != i ? i - 1 : up < 0 ? i : up);
  }
  return a;
 }
public:
 LCA()= default;
 // t は作ったあとに捨ててよい。
 explicit LCA(const Tree& t): pos_(t.n), vert_(t.vert_, t.vert_ + t.n), rt_(t.n), rm_(parents(t)) {
  for(int v= 0; v < t.n; ++v) pos_[v]= t.pe_[2 * v];
  // 位置 i が鎖の先頭なら、鎖の親の位置 (無ければ自分) の根を写す。そうでなければ前の位置と同じ木。
  for(int i= 0; i < t.n; ++i) {
   const auto c= t.ch_[i];
   const int hd= hld_internal::head_of(c), up= hld_internal::up_of(c);
   rt_[i]= hd != i ? rt_[i - 1] : up < 0 ? i : rt_[up];
  }
 }
 // 同じ木の 2 頂点の lca。
 int operator()(int u, int v) const {
  assert(rt_[pos_[u]] == rt_[pos_[v]]);
  int x= pos_[u], y= pos_[v];
  if(x == y) return u;
  if(x > y) std::swap(x, y);
  return vert_[int(rm_.min(x + 1, y + 1))];
 }
};
