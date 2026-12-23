#pragma once
#include <algorithm>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/algo/compute/geo/delaunay_edges.hpp"
#include "neo/base/core/geo/Point.hpp"
#include "neo/base/core/util/radix_sort.hpp"
#include "neo/base/ds/set/UnionFind.hpp"
// ユークリッド距離の MST。最小全域木の辺はドロネー三角形分割の辺に入るので、ドロネーの辺だけを
// 距離の 2 乗で並べて Kruskal する。距離の 2 乗の順と距離の順は同じなので、2 乗のまま比べてよい。
// 距離の 2 乗は辺ごとに 1 回だけ計算し、どれも 64 bit に収まるなら radix_sort で並べる。
template <class K> std::vector<std::pair<int, int>> euclidean_mst(const std::vector<Point<K>>& ps) {
 const auto es= delaunay_edges(ps);
 UnionFind uf(ps.size());
 std::vector<std::pair<int, int>> res;
 if(ps.size() > 1) res.reserve(ps.size() - 1);
 const auto take= [&](int u, int v) {
  if(!uf.same(u, v)) uf.unite(u, v), res.emplace_back(u, v);
 };
 using D= std::decay_t<decltype(dist2(ps[0], ps[0]))>;
 if constexpr(std::is_integral_v<K> && sizeof(K) <= 8) {
  struct E {
   unsigned long long d;
   int u, v;
  };
  std::vector<E> a;
  a.reserve(es.size());
  bool fits= true;
  for(const auto& [u, v]: es) {
   const D d= dist2(ps[u], ps[v]);
   fits&= d <= D(~0ull);
   a.push_back({(unsigned long long)d, u, v});
  }
  if(fits) {
   radix_sort(a, [](const E& e) { return e.d; });
   for(const E& e: a) take(e.u, e.v);
   return res;
  }
 }
 std::vector<std::pair<D, std::pair<int, int>>> a;
 a.reserve(es.size());
 for(const auto& e: es) a.emplace_back(dist2(ps[e.first], ps[e.second]), e);
 std::sort(a.begin(), a.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
 for(const auto& [d, e]: a) take(e.first, e.second);
 return res;
}
