#pragma once
#include <cassert>
#include <utility>
#include <vector>
#include "neo/base/ds/set/DaryHeap.hpp"
#include "neo/base/ds/set/UnionFind.hpp"
// 根付き木の頂点に 2 つの重み c[v], d[v] を置き、親が子より先に来る並べ方 (トポロジカル順序) のうち、
// 費用 X = Σ_i c[p_i] * (p_i より前に来る頂点の d の和) を最小にするものを求める (p は並べ方)。
// 木の先行制約つきの 1 機械のスケジューリング (Σ w_j C_j の最小化) と同じ形で、比 c/d がいちばん
// 大きい成分を親の成分の直後に併合していく Sidney 分解 (Horn の方法)。ヒープと union-find で O(n log n)。
// par[v] は頂点 v の親で、根は -1。par は 1 つの根付き木を表すこと (根はちょうど 1 つ)。
// c[v], d[v] は 0 以上で、(c の総和) × (d の総和) が T に収まること。比の比較は割り算をせずに
// 成分の和どうしの掛け算で行い、費用も同じ形の積の和なので、この 1 つの前提で足りる。
// 返すのは {最適な並べ方 (頂点の列), 費用}。費用の最小値は入力で決まるが、それをとる並べ方は
// 1 つとは限らない。比が等しい成分どうしはどちらを先にしても費用は同じで、この実装では成分の上端
// (親が成分の外にある頂点) の添字が小さいほうを先にする。
//
// 中は、成分ごとに c と d の和と、並べ方を鎖 (nxt) で持つ。成分の上端を代表にして、union-find で
// 成分を引く。比は DaryHeap の鍵にする。DaryHeap は最小を取り出すので、比の大小を反転した鍵
// (比が大きいほど小さい) を渡す。成分を親の成分に併合すると、子の比は親の比以上なので併合後の比は
// 親の比以上になり、鍵は下がるだけなので push_or_decrease が使える。(0, 0) の成分は比を持たない
// ものとして、鍵をいちばん大きくして最後に回す。
namespace sidney_decomposition_internal {
// DaryHeap の鍵。比 c/d の大きいほうを小さい (先に取り出す) とする。比が等しいときは v の小さいほう。
// (0, 0) は比を持たないものとして、どの (0, 0) でない鍵よりも大きくする。
template <class T> struct Key {
 T c, d;
 int v;
 [[gnu::always_inline]] bool operator<(const Key& o) const {
  const bool e= c == 0 && d == 0, oe= o.c == 0 && o.d == 0;
  if(e || oe) {
   if(!oe) return false;
   if(!e) return true;
   return v < o.v;
  }
  const T lhs= c * o.d, rhs= o.c * d;
  return lhs != rhs ? lhs > rhs : v < o.v;
 }
};
}  // namespace sidney_decomposition_internal

template <class T> std::pair<std::vector<int>, T> sidney_decomposition(const std::vector<int>& par, const std::vector<T>& c, const std::vector<T>& d) {
 const int n= par.size();
 assert((int)c.size() == n && (int)d.size() == n);
 if(n == 0) return {{}, T(0)};
 int root= -1;
 for(int v= 0; v < n; ++v) {
  if(par[v] != -1) continue;
  assert(root == -1);
  root= v;
 }
 assert(root != -1);
 std::vector<T> sum_c= c, sum_d= d;
 std::vector<int> tail(n), nxt(n, -1), top(n);
 for(int v= 0; v < n; ++v) tail[v]= v, top[v]= v;
 UnionFind uf(n);
 DaryHeap<sidney_decomposition_internal::Key<T>> heap(n);
 for(int v= 0; v < n; ++v)
  if(v != root) heap.push_or_decrease(v, {sum_c[v], sum_d[v], v});
 for(int it= 1; it < n; ++it) {
  const int t= heap.pop().second;
  const int pt= top[uf.find(par[t])];
  nxt[tail[pt]]= t, tail[pt]= tail[t];
  sum_c[pt]+= sum_c[t], sum_d[pt]+= sum_d[t];
  uf.unite(t, pt);
  top[uf.find(t)]= pt;
  if(pt != root) heap.push_or_decrease(pt, {sum_c[pt], sum_d[pt], pt});
 }
 std::vector<int> ord;
 ord.reserve(n);
 for(int v= root; v != -1; v= nxt[v]) ord.push_back(v);
 assert((int)ord.size() == n);
 T cost= 0, sum_d_so_far= 0;
 for(int v: ord) cost+= c[v] * sum_d_so_far, sum_d_so_far+= d[v];
 return {std::move(ord), cost};
}
