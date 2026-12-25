#pragma once
#include <cassert>
#include <utility>
#include <vector>
#include "neo/algo/count/graph/matrix_tree.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/nt/factorial.hpp"
// BEST 定理。有向グラフ (n 頂点、辺の並び es、辺 i は es[i] の [0] から [1] へ) のオイラー閉路の数を Z で返す。
// オイラー閉路は、辺の番号の列が全辺の順列で、続く 2 本がつながり、最後の辺の終点が最初の辺の始点に戻るもの。
// 巡回シフトで移り合うもの (同じ辺から始まるもの) を同じと数える。自己ループと多重辺があってよい。
// 入次数と出次数が等しくない頂点があれば 0 を返す。辺が 0 本なら 1 を返す (空の閉路を 1 つと数える)。
// 辺を持つ頂点が 1 つの成分に繋がっていないときも 0 になる (根へ向かう全域有向木の数が 0)。
// そうでなければ、オイラー閉路の数は (根へ向かう全域有向木の数) × Π_v (outdeg(v) - 1)! で、
// 木の数は行列木定理 (matrix_tree_directed_to_root) で求める。辺を持たない頂点は木の数にも積にも入れない。
// Z は ZMod で、法は素数、最大の出次数は法より小さいこと (Factorial が使う)。
template <class Z, EdgeRange Es> Z best_theorem(int n, const Es& es) {
 assert(0 <= n);
 std::vector<int> indeg(n, 0), outdeg(n, 0);
 int root= -1;
 for(const auto& [u, v]: es) {
  assert(0 <= u && u < n && 0 <= v && v < n);
  ++outdeg[u], ++indeg[v];
  root= u;
 }
 if(root < 0) return Z(1);
 for(int v= 0; v < n; ++v)
  if(indeg[v] != outdeg[v]) return Z(0);
 std::vector<int> id(n, -1);
 int k= 0;
 for(int v= 0; v < n; ++v)
  if(outdeg[v] > 0) id[v]= k++;
 Z ans;
 if(k == n) ans= matrix_tree_directed_to_root<Z>(n, es, root);
 else {
  std::vector<std::pair<int, int>> cs;
  cs.reserve(es.size());
  for(const auto& [u, v]: es) cs.emplace_back(id[u], id[v]);
  ans= matrix_tree_directed_to_root<Z>(k, cs, id[root]);
 }
 Factorial<Z> fac;
 for(int v= 0; v < n; ++v)
  if(outdeg[v] > 0) ans*= fac.fact(outdeg[v] - 1);
 return ans;
}
