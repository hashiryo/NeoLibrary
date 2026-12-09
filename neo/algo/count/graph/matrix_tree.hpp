#pragma once
#include <cassert>
#include <utility>
#include "neo/base/core/linalg/Matrix.hpp"
#include "neo/algo/compute/linalg/det.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
// 行列木定理。辺の列からラプラシアンを作り、1 頂点の行と列を除いた行列式を det で求める。
//   matrix_tree (無向): 全域木の数。辺 (u, v) は両向きに効く。自己ループは数えない。多重辺は本数だけ数える。
//   matrix_tree_directed_from_root: 根から全ての頂点に到達できる全域有向木の数。辺 (u, v) は u -> v。
//     入次数のラプラシアン (対角に入次数、辺 u -> v で (u, v) に -1) から根の行と列を除く。
//   matrix_tree_directed_to_root: 全ての頂点から根に到達できる全域有向木の数。向きを逆にして同じことをする。
// 頂点 1 個のグラフはどれも 1 (辺が自己ループだけでも 1)。多重辺と自己ループも渡せる。
// 辺の列は EdgeRange (neo/base/core/graph/EdgeRange.hpp) なら何でもよい。要素は構造化束縛で (u, v) に分けられること。
namespace matrix_tree_internal {
// 頂点 r を除いたあとの添字。x < r ならそのまま、x > r なら 1 つ前。
[[gnu::always_inline]] inline int skip(int x, int r) { return x < r ? x : x - 1; }
}  // namespace matrix_tree_internal
template <class Z, EdgeRange Es> Z matrix_tree(int n, const Es& es) {
 assert(1 <= n);
 const Z one= Z(1);
 Matrix<Z> L(n - 1, n - 1);
 for(const auto& [u, v]: es) {
  assert(0 <= u && u < n && 0 <= v && v < n);
  if(u == v) continue;
  if(u) L[u - 1][u - 1]+= one;
  if(v) L[v - 1][v - 1]+= one;
  if(u && v) L[u - 1][v - 1]-= one, L[v - 1][u - 1]-= one;
 }
 return det(std::move(L));
}
template <class Z, EdgeRange Es> Z matrix_tree_directed_from_root(int n, const Es& es, int root) {
 assert(1 <= n && 0 <= root && root < n);
 const Z one= Z(1);
 Matrix<Z> L(n - 1, n - 1);
 for(const auto& [u, v]: es) {
  assert(0 <= u && u < n && 0 <= v && v < n);
  if(u == v || v == root) continue;
  const int iv= matrix_tree_internal::skip(v, root);
  L[iv][iv]+= one;
  if(u != root) L[matrix_tree_internal::skip(u, root)][iv]-= one;
 }
 return det(std::move(L));
}
template <class Z, EdgeRange Es> Z matrix_tree_directed_to_root(int n, const Es& es, int root) {
 assert(1 <= n && 0 <= root && root < n);
 const Z one= Z(1);
 Matrix<Z> L(n - 1, n - 1);
 for(const auto& [u, v]: es) {
  assert(0 <= u && u < n && 0 <= v && v < n);
  if(u == v || u == root) continue;
  const int iu= matrix_tree_internal::skip(u, root);
  L[iu][iu]+= one;
  if(v != root) L[matrix_tree_internal::skip(v, root)][iu]-= one;
 }
 return det(std::move(L));
}
