#pragma once
#include <algorithm>
#include <cstddef>
#include <vector>
#include "neo/base/core/util/mmap_alloc.hpp"
#include "neo/base/ds/range/RangeMin.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 今の提出が HeavyLightDecomposition と書いても組めるように、旧い名前の別名も見せる。
#include "neo/base/ds/tree/HeavyLightDecomposition.hpp"
// 木 (森でもよい) の lca を O(1) で答える。別の木の 2 頂点には -1 を返す。
// すべての根の親になる仮の頂点 -1 を足して 1 つの木とみなし、行きがけ順の位置 0 に置く。位置 i の頂点の親の位置を A[i] に並べ、
// 区間最小 (RangeMin) を載せる。u と v の位置を x < y とすると、A[x + 1, y] の最小の位置の頂点が lca になる。u が v の祖先なら u の
// 位置が、そうでなければ lca から v へ向かう子の親として lca の位置が範囲に現れ、範囲の頂点はどれも lca の真の子孫なので、
// 親の位置が lca より前に行くことはない。親の列から作るときは、行きがけ順を自分で配る (子は番号順で、重い子を先にしない)。
// 表は N = 5 * 10^5 で 10 MB ほど。Tree の lca は鎖を上がる O(log N) で、二分木のような形では 3.8 倍ほど遅く、一直線に近い
// 木ではこちらより速い (記録は algo-notes の notes/rmq.md と notes/tree-queries.md)。
class LCA {
 // 512 KB 以上の表は huge page に載せる (4 KB のページに初めて触る手間が、組み立ての時間の 1/4 ほどを占めるため)。
 template <class T> using Vec= std::vector<T, alloc_internal::MmapAllocNoInit<T, std::size_t(1) << 19>>;
 Vec<int> pos_;   // pos_[v + 1] が頂点 v の位置 (1 以上)。pos_[0] は仮の頂点の 0
 Vec<int> vert_;  // 位置 → 頂点。vert_[0] は -1
 RangeMin rm_;
public:
 LCA()= default;
 // t は作ったあとに捨ててよい。Tree の位置では、鎖の先頭でない頂点の親はすぐ前の位置、鎖の先頭の親は鎖の組の上位 32 bit にある
 // (根なら -1)。位置の順に鎖の組を読むだけで A を作れる。
 explicit LCA(const Tree& t): pos_(t.n + 1), vert_(t.n + 1), rm_(t.n + 1, [&](unsigned* a) {
  a[0]= 0;
  for(int i= 0; i < t.n; ++i) {
   const auto c= t.ch_[i];
   a[i + 1]= unsigned(hld_internal::head_of(c) != i ? i : hld_internal::up_of(c) + 1);
  }
 }) {
  pos_[0]= 0, vert_[0]= -1;
  for(int v= 0; v < t.n; ++v) pos_[v + 1]= t.pe_[2 * v] + 1;
  std::copy(t.vert_, t.vert_ + t.n, vert_.begin() + 1);
 }
 // 親の列から (根は par[v] < 0)。どの i も par[i] < i なら、重軽分解を作らず、子を番号順にたどる行きがけ順を 2 回の走査で配る。
 // そうでなければ Tree を作ってから写す。
 explicit LCA(const std::vector<int>& par) {
  const int n= int(par.size());
  bool ok= true;
  for(int i= 0; i < n; ++i) ok&= par[i] < i;
  if(!ok) {
   *this= LCA(Tree(par));
   return;
  }
  pos_.resize(n + 1), vert_.resize(n + 1);
  Vec<int> nxt(n + 1);  // まず部分木の大きさ。頂点を置いたあとは、次の子を置く位置に書き換える
  std::fill(nxt.begin(), nxt.end(), 1);
  for(int i= n; i > 0; --i) nxt[std::max(par[i - 1], -1) + 1]+= nxt[i];
  rm_= RangeMin(n + 1, [&](unsigned* a) {
   pos_[0]= 0, vert_[0]= -1, a[0]= 0, nxt[0]= 1;
   for(int i= 1; i <= n; ++i) {
    const int p= std::max(par[i - 1], -1) + 1, x= nxt[p];
    nxt[p]+= nxt[i], nxt[i]= x + 1;
    pos_[i]= x, vert_[x]= i - 1, a[x]= unsigned(pos_[p]);
   }
  });
 }
 // u と v の lca。別の木なら -1。
 int operator()(int u, int v) const {
  const int x= pos_[u + 1], y= pos_[v + 1];
  return x == y ? u : vert_[rm_.min(std::min(x, y) + 1, std::max(x, y) + 1)];
 }
};
