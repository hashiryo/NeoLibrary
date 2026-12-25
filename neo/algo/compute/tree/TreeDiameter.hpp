#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 木 (森は受けない) の直径と中心。辺の重みは骨格の決まりに合わせて、子の頂点に親への辺の重みを載せた配列で受ける (根の値は使わない)。
//   TreeDiameter<int> d= tree_diameter(t);                   // 重みなし
//   TreeDiameter<W> d= tree_diameter(t, w);                  // 重み付き (w[v] が親への辺の重み。根の値は使わない)
//   TreeDiameter<W> d= tree_diameter(n, edges, w);           // 辺の列と辺ごとの重みから。中で骨格 Tree を組む
// TreeDiameter<W> のメンバ:
//   length   直径の長さ (道の上の重みの和)
//   u, v     直径の両端。u は骨格の根から最も遠い頂点で、v は u から最も遠い頂点
//   path     u から v への道の頂点の列 (両端を含む)
//   centers  離心数 (ほかの頂点までの距離の最大) が最小の頂点の列。重みが正なら 1 つか 2 つ
// 手順は 2 回の幅優先と、u と v からの距離の走査。木では、任意の頂点 x の離心数が max(du[x], dv[x]) になる (u, v は直径の両端)。
// 重みは 0 以上を前提にする (負だと 2 回の幅優先が最遠の頂点を求めない)。重みが 0 の辺があると、中心が 3 つ以上になることがある。
// 再帰しない。計算量は O(N)、返す道と中心の分だけメモリを使う。
template <class W= int> struct TreeDiameter {
 W length= 0;
 int u= -1, v= -1;
 std::vector<int> path;
 std::vector<int> centers;
};
namespace tree_diameter_internal {
template <class W> struct UnitWeight {
 [[gnu::always_inline]] W operator()(int) const { return W(1); }
};
template <class W> struct ArrayWeight {
 const W* w;
 [[gnu::always_inline]] W operator()(int v) const { return w[v]; }
};
// s から幅優先し、頂点 x の距離を d[x]、幅優先の親を p[x] に書いて、最も遠い頂点を返す。
// 骨格の子は下り、骨格の親は上りとして見る。木なので、幅優先の親以外の隣はまだ見ていない。
template <class W, class Weight>
int bfs_far(const Tree& t, int s, W* d, int* p, int* q, const Weight& weight) {
 std::size_t head= 0, tail= 1;
 int far= s;
 q[0]= s, d[s]= W(0), p[s]= -1;
 while(head < tail) {
  const int x= q[head++];
  if(d[far] < d[x] || (d[far] == d[x] && x < far)) far= x;
  for(const int y: t.children(x))
   if(y != p[x]) p[y]= x, d[y]= d[x] + weight(y), q[tail++]= y;
  const int up= t.parent(x);
  if(up >= 0 && p[x] != up) p[up]= x, d[up]= d[x] + weight(x), q[tail++]= up;
 }
 return far;
}
template <class W, class Weight> TreeDiameter<W> run(const Tree& t, const Weight& weight) {
 TreeDiameter<W> res;
 const int n= int(t.size());
 if(n == 0) return res;
#ifndef NDEBUG
 int roots= 0;
 for(int v= 0; v < n; ++v) roots+= t.parent(v) < 0;
 assert(roots == 1);  // 森は受けない
#endif
 std::vector<W> du(n), dv(n);
 std::vector<int> q(n), par(n);
 // 骨格の位置は親が子より先なので、根からの距離は位置の順に 1 回走査すれば出る。
 const int rt= t.to_vertex(0);
 du[rt]= W(0);
 for(int i= 1; i < n; ++i) {
  const int x= t.to_vertex(i);
  du[x]= du[t.parent(x)] + weight(x);
 }
 // 最遠の頂点が複数あるときは、番号の小さい方を選ぶ (組み立て方が違っても同じ答えにする)。
 int u= rt;
 for(int i= 1; i < n; ++i) {
  const int x= t.to_vertex(i);
  if(du[u] < du[x] || (du[u] == du[x] && x < u)) u= x;
 }
 const int v= bfs_far(t, u, du.data(), par.data(), q.data(), weight);
 res.length= du[v], res.u= u, res.v= v;
 // v から u へ幅優先の親をたどり、道を u から v の順に直す。
 res.path.clear(), res.path.reserve(std::size_t(n));
 for(int x= v; x >= 0; x= par[x]) res.path.push_back(x);
 std::reverse(res.path.begin(), res.path.end());
 // v からの距離。道の復元が済んだので、幅優先の親の配列は上書きしてよい。
 bfs_far(t, v, dv.data(), par.data(), q.data(), weight);
 // 離心数 max(du[x], dv[x]) の最小の頂点が中心。
 W best= du[0] > dv[0] ? du[0] : dv[0];
 res.centers.push_back(0);
 for(int x= 1; x < n; ++x) {
  const W e= du[x] > dv[x] ? du[x] : dv[x];
  if(e < best) best= e, res.centers.assign(1, x);
  else if(e == best) res.centers.push_back(x);
 }
 return res;
}
}  // namespace tree_diameter_internal
// 重みなしの直径 (辺の重みはすべて 1)。
inline TreeDiameter<int> tree_diameter(const Tree& t) { return tree_diameter_internal::run<int>(t, tree_diameter_internal::UnitWeight<int>()); }
// 子の頂点に親への辺の重みを載せた配列から。w の長さは t.size() で、根の値は使わない。
template <class W> TreeDiameter<W> tree_diameter(const Tree& t, const std::vector<W>& w) {
 assert(w.size() == t.size());
 return tree_diameter_internal::run<W>(t, tree_diameter_internal::ArrayWeight<W>{w.data()});
}
// 辺の列と辺ごとの重みの列から。辺の並びは EdgeRange (構造化束縛で 2 つの端点に分けられる要素の並び)。中で骨格 Tree を組む。
template <EdgeRange Es, class W> TreeDiameter<W> tree_diameter(int n, const Es& edges, const std::vector<W>& w) {
 Tree t(n, edges);
 std::vector<W> wv(std::size_t(n), W(0));
 std::size_t i= 0;
 for(const auto& e: edges) {
  const auto& [a, b]= e;
  const int c= t.parent(int(a)) == int(b) ? int(a) : int(b);
  wv[std::size_t(c)]= w[i++];
 }
 return tree_diameter(t, wv);
}
