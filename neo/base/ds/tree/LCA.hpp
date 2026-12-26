#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/core/util/mmap_alloc.hpp"
#include "neo/base/ds/range/RangeMin.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 今の提出が HeavyLightDecomposition と書いても組めるように、旧い名前の別名も見せる。
#include "neo/base/ds/tree/HeavyLightDecomposition.hpp"
// 木の lca を O(1) で答える。Tree の位置 (行きがけ順) で、位置 i の頂点の親の位置を A[i] に並べ、区間最小
// (RangeMin) を載せる。u と v の位置を x < y とすると、A[x + 1, y] の最小の位置の頂点が lca になる。u が v の祖先なら u の
// 位置が、そうでなければ lca から v へ向かう子の親として lca の位置が範囲に現れ、範囲の頂点はどれも lca の真の子孫なので、
// 親の位置が lca より前に行くことはない。親の列から作るときは、行きがけ順を自分で配る (子は番号順で、重い子を先にしない)。
// 表は N = 5 * 10^5 で 8 MB ほど。Tree の lca は鎖を上がる O(log N) で、二分木のような形では 3.8 倍ほど遅く、一直線に近い
// 木ではこちらより速い (記録は algo-notes の notes/rmq.md と notes/tree-queries.md)。
// 同じ木の 2 頂点だけを受ける (森の別の木の 2 頂点は assert で止める)。
class LCA {
 // 512 KB 以上の表は huge page に載せる (4 KB のページに初めて触る手間が、組み立ての時間の 1/4 ほどを占めるため)。
 template <class T> using Vec= std::vector<T, alloc_internal::MmapAllocNoInit<T, std::size_t(1) << 19>>;
 Vec<std::array<int, 2>> pr_;  // 頂点 → {位置, その頂点が属する木の根の位置}。根の位置は同じ木かの検査だけに使う
 Vec<int> vert_;  // 位置 → 頂点
 RangeMin rm_;
 // 位置 i の頂点の親の位置。Tree の位置では、鎖の先頭でない頂点の親はすぐ前の位置、鎖の先頭の親は鎖の組の上位 32 bit にある。
 // 位置の順に鎖の組を読むだけで作れる。根は自分の位置 (使われない)。
 static Vec<unsigned> parents(const Tree& h) {
  const int n= h.n;
  Vec<unsigned> a(n);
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
 explicit LCA(const Tree& t): pr_(t.n), vert_(t.vert_, t.vert_ + t.n), rm_(parents(t).data(), t.n) {
  // 位置 i が鎖の先頭なら、鎖の親の位置 (無ければ自分) の根を写す。そうでなければ前の位置と同じ木。
  Vec<int> rt(t.n);
  for(int i= 0; i < t.n; ++i) {
   const auto c= t.ch_[i];
   const int hd= hld_internal::head_of(c), up= hld_internal::up_of(c);
   rt[i]= hd != i ? rt[i - 1] : up < 0 ? i : rt[up];
  }
  for(int v= 0; v < t.n; ++v) pr_[v]= {t.pe_[2 * v], rt[t.pe_[2 * v]]};
 }
 // 親の列から (根は par[v] < 0)。根が 0 だけで i >= 1 が par[i] < i なら、重軽分解を作らず、子を番号順にたどる行きがけ順を
 // 2 回の走査で配る。そうでなければ Tree を作ってから写す。
 explicit LCA(const std::vector<int>& par) {
  const int n= int(par.size());
  bool ok= n > 0 && par[0] < 0;
  for(int i= 1; i < n; ++i) ok&= unsigned(par[i]) < unsigned(i);
  if(!ok) {
   *this= LCA(Tree(par));
   return;
  }
  pr_.resize(n), vert_.resize(n);
  Vec<unsigned> a(n);
  Vec<int> nxt(n);  // まず部分木の大きさ。頂点を置いたあとは、次の子を置く位置に書き換える
  std::fill(nxt.begin(), nxt.end(), 1);
  for(int i= n - 1; i > 0; --i) nxt[par[i]]+= nxt[i];
  pr_[0]= {0, 0}, vert_[0]= 0, a[0]= 0, nxt[0]= 1;
  for(int i= 1; i < n; ++i) {
   const int p= par[i], x= nxt[p];
   nxt[p]+= nxt[i], nxt[i]= x + 1;
   pr_[i]= {x, 0}, vert_[x]= i, a[x]= unsigned(pr_[p][0]);
  }
  rm_= RangeMin(a.data(), n);
 }
 // 同じ木の 2 頂点の lca。
 int operator()(int u, int v) const {
  assert(pr_[u][1] == pr_[v][1]);
  int x= pr_[u][0], y= pr_[v][0];
  if(x == y) return u;
  if(x > y) std::swap(x, y);
  return vert_[int(rm_.min(x + 1, y + 1))];
 }
};
