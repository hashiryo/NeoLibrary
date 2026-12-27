#pragma once
#include <array>
#include <cstddef>
#include <vector>
#include "neo/algo/decide/graph/biconnected_components.hpp"
// 無向グラフの block-cut 木。二重連結成分 (関節点で分けた成分) の塊と、元の頂点を結ぶ森を辺の並びで作る。
//   BlockCutTree::n:  木の頂点の数。0 以上 n 未満が元の頂点で、n 以上が塊 (二重連結成分)。
//   BlockCutTree::es: 木の辺。各辺は塊と、その成分に入る元の頂点を結ぶ。EdgeRange なので、そのまま adjacency_vertex に渡せる。
// 塊の番号は元の n から順に、biconnected_components が成分を出す順に振る。辺を持たない頂点 (孤立点) の塊は、そのあとに頂点の
// 番号の順で振る (今の Library の block_cut_tree と同じ)。孤立点は、その頂点だけの塊を作る。自己ループは無いものとし、多重辺は
// あってもよい。
// 中は biconnected_components の核 (剥がしと Hopcroft–Tarjan) をそのまま呼び、成分を塊に直す。成分を出す順は今の Library の
// DFS の順とは違うので、塊の番号は今の Library と同じ付け方 (n から、孤立点は最後) だが、番号そのものは一致しない。
struct BlockCutTree {
 int n;                               // 木の頂点の数
 std::vector<std::array<int, 2>> es;  // 木の辺 (塊と元の頂点を結ぶ)
};
template <EdgeRange Es>
inline BlockCutTree block_cut_tree(int n, const Es& es) {
 const auto bc= biconnected_components(n, es);
 BlockCutTree res{n, {}};
 res.es.reserve(bc.start[bc.count]);
 // 辺を持つ頂点の塊を先に、孤立点の塊 (1 頂点の成分) を後に振る。
 for(const bool one: {false, true})
  for(int c= 0; c < bc.count; ++c) {
   const int b= bc.start[c], e= bc.start[c + 1];
   if((e - b == 1) != one) continue;
   for(int j= b; j < e; ++j) res.es.push_back({res.n, bc.vertex[j]});
   ++res.n;
  }
 return res;
}
