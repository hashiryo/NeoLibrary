#pragma once
#include <array>
#include <cstddef>
#include <vector>
#include "neo/algo/decide/graph/biconnected_components.hpp"
// 無向グラフの block-cut 木。二重連結成分 (関節点で分けた成分) の塊と、元の頂点を結ぶ森を辺の並びで作る。
//   BlockCutTree::n:  木の頂点の数。0 以上 n 未満が元の頂点で、n 以上が塊 (二重連結成分)。
//   BlockCutTree::es: 木の辺。各辺は塊と、その成分に入る元の頂点を結ぶ。EdgeRange なので、そのまま adjacency_vertex に渡せる。
// 塊の番号は元の n から順に、biconnected_components が成分を出す順に振る。辺を持たない頂点 (孤立点) の塊は、そのあとに頂点の
// 番号の順で振る (今の Library の block_cut_tree と同じ)。孤立点は、その頂点だけの塊を作る。自己ループは塊を作らず、自己ループ
// だけを持つ頂点は孤立点にしない (辺があるので。これも今の Library と同じ)。多重辺はあってもよい。
// 中は biconnected_components の核 (剥がしと Hopcroft–Tarjan) をそのまま呼び、成分を塊に直す。成分を出す順は今の Library の
// DFS の順とは違うので、塊の番号は今の Library と同じ付け方 (n から、孤立点は最後) だが、番号そのものは一致しない。
struct BlockCutTree {
 int n;                               // 木の頂点の数
 std::vector<std::array<int, 2>> es;  // 木の辺 (塊と元の頂点を結ぶ)
};
namespace block_cut_tree_internal {
// 自己ループを除いた辺の列から木を組む。has[v] は v が (自己ループを含めて) 辺を持つか。
template <EdgeRange Es>
inline BlockCutTree build(int n, const Es& es, const std::vector<char>& has) {
 const auto bc= biconnected_components(n, es);
 BlockCutTree res{n, {}};
 res.es.reserve(bc.start[bc.count]);
 int k= n;
 // 辺を持つ頂点の塊を先に振る。1 頂点の成分は孤立点か、自己ループだけの頂点なので、後ろの 2 つ目のループで扱う。
 for(int c= 0; c < bc.count; ++c) {
  const int b= bc.start[c], e= bc.start[c + 1];
  if(e - b == 1) continue;
  for(int j= b; j < e; ++j) res.es.push_back({k, bc.vertex[j]});
  ++k;
 }
 // 孤立点の塊は最後に、頂点の番号の順で振る。自己ループだけを持つ頂点は塊を作らない。
 for(int c= 0; c < bc.count; ++c) {
  const int b= bc.start[c], e= bc.start[c + 1];
  if(e - b != 1) continue;
  const int v= bc.vertex[b];
  if(has[v]) continue;
  res.es.push_back({k, v});
  ++k;
 }
 res.n= k;
 return res;
}
}  // namespace block_cut_tree_internal
template <EdgeRange Es>
inline BlockCutTree block_cut_tree(int n, const Es& es) {
 // 自己ループは塊を作らない。自己ループだけを持つ頂点は、辺があるので孤立点にしない (今の Library と同じ)。
 std::vector<char> has(n, 0);
 bool loop= false;
 for(std::size_t i= 0; i < es.size(); ++i) {
  const auto& [u, v]= es[i];
  has[u]= 1, has[v]= 1;
  loop|= (u == v);
 }
 if(!loop) return block_cut_tree_internal::build(n, es, has);
 // biconnected_components は自己ループを受けないので、除いた列を作る。
 std::vector<std::array<int, 2>> es2;
 es2.reserve(es.size());
 for(std::size_t i= 0; i < es.size(); ++i) {
  const auto& [u, v]= es[i];
  if(u != v) es2.push_back({u, v});
 }
 return block_cut_tree_internal::build(n, es2, has);
}
