#pragma once
#include <algorithm>
#include <cassert>
#include <utility>
#include <vector>
#include "neo/algo/optimize/cover/min_set_cover.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフの最小支配集合 (minimum dominating set) を求める。頂点は 0 から n - 1 の番号で、edges は辺 {u, v} の列
// (要素を構造化束縛で 2 つの端点に分けられる並びなら何でもよい。EdgeRange)。返すのは大きさが最小の支配集合で、
// 頂点の番号を昇順に並べたもの。空のグラフ (n == 0) なら空の列を返す。
// 支配集合とは、どの頂点 v についても v 自身か v の隣の頂点が集合に入っている頂点の集合。自己ループ (u == v) は
// 無視し、多重辺は 1 本と同じに扱う (どちらも閉近傍 N[v] を変えない)。両端の外れた辺は assert で止める。
// 閉近傍 N[v] (v と v の隣の頂点) を集合 v とする最小集合被覆に帰着し、minimum_set_cover を呼ぶ。各頂点 v は
// 自分自身を覆うので、覆えないことは無く、答えは必ずある。
template <EdgeRange Es>
inline std::vector<int> minimum_dominating_set(int n, const Es& edges) {
 assert(n >= 0);
 std::vector<std::vector<int>> sets(n);
 for(int v= 0; v < n; ++v) sets[v].push_back(v);
 for(auto [u, v]: edges) {
  assert(0 <= u && u < n && 0 <= v && v < n);
  if(u == v) continue;
  sets[u].push_back(v);
  sets[v].push_back(u);
 }
 for(auto& s: sets) {
  std::sort(s.begin(), s.end());
  s.erase(std::unique(s.begin(), s.end()), s.end());
 }
 return *minimum_set_cover(n, sets);
}
