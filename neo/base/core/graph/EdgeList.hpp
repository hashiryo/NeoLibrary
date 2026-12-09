#pragma once
#include <cstddef>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 辺の列。辺は 2 つの端点 (頂点の番号) を持つ struct で、構造化束縛で [u, v] に分けられる。辺の型を決め打ちせず、
// 要素を構造化束縛で 2 つの端点に分けられる並びなら何でもアルゴリズムに渡せる (vector<Edge>、vector<array<int, 2>>、
// vector<pair<int, int>>)。EdgeList は入力を読むときの入れ物で、アルゴリズムには並び (es) だけを渡す。
//   Edge:     メンバ 2 つ (u, v)。to(x) は両端の XOR で、x が u なら v、v なら u を返す。
//   EdgeList: 頂点の数 n と辺の列 es。add_edge(u, v) は辺の番号 (0 始まり) を返す。1 始まりの入力を直す口は
//             付けない (呼ぶ側で a - 1, b - 1 とする)。
// 辺の並びを受ける口の判定 (EdgeRange) は EdgeRange.hpp にある。アルゴリズムはそちらだけを include する。
struct Edge {
 int u, v;
 int to(int x) const { return u ^ v ^ x; }
};
struct EdgeList {
 int n= 0;
 std::vector<Edge> es;
 EdgeList()= default;
 explicit EdgeList(int n): n(n) {}
 EdgeList(int n, std::size_t m): n(n), es(m) {}
 int add_edge(int u, int v) {
  es.push_back({u, v});
  return int(es.size()) - 1;
 }
};
