#pragma once
#include <cassert>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/graph/adjacency.hpp"
// Euler 路 (オイラー路)。すべての辺をちょうど 1 回ずつ通る歩行で、始点と終点が違ってもよい (閉路でもよい)。
// euler_trail_directed(n, es) は有向辺の並びを受け、euler_trail_undirected(n, es) は無向辺の並びを受ける。
// どちらも、Euler 路があれば頂点の列 (長さ m + 1) と辺の番号の列 (長さ m) を返し、無ければ std::nullopt を返す。
// 辺は es の番号で返す。多重辺、自己ループがあってよい。
//
// 判定と構成は Hierholzer の方法。まず次数を見て、有向なら (出次数 - 入次数) が +1 の頂点が高々 1 つ、-1 の
// 頂点が高々 1 つで、ほかは 0 であることを確かめる (どちらも無ければ、辺のある頂点をどれでも始点にする)。
// 無向なら奇数の次数の頂点が 0 個か 2 個であることを確かめる。そのうえで、始点から行きがけの深さ優先で辺を 1 本ずつ
// 使い、行き止まりから戻りながら頂点を書く (後ろから書くので、そのまま歩く順になる)。次数の条件が合っていれば、始点から
// 届かない辺があるときに限り、使う辺が m 本より少なくなるので、連結かどうかは別に調べない。O(n + m)。
struct EulerTrail {
 std::vector<int> vertex;  // 長さ m + 1。vertex[i] から vertex[i + 1] へ辺 edge[i] で進む
 std::vector<int> edge;    // 長さ m。辺の番号
};
namespace euler_trail_internal {
// g の頂点 s から Hierholzer の方法でたどる。skip(a) が真の辺は使い済みとして飛ばし、使う辺は take(a) で印を付ける。
// 使った辺が m 本なら Euler 路を返す。
template <class Skip, class Take>
std::optional<EulerTrail> walk(const CSR<Arc>& g, int m, int s, Skip skip, Take take) {
 std::vector<int> ptr(g.start.begin(), g.start.end() - 1);
 EulerTrail ret{std::vector<int>(m + 1), std::vector<int>(m)};
 std::vector<std::pair<int, int>> stk;  // 道の上の (頂点, その頂点へ入ってきた辺)
 stk.reserve(m);
 int k= m, x= s, in= -1;  // k は次に頂点を書く位置
 while(true) {
  int& p= ptr[x];
  const int end= g.start[x + 1];
  while(p < end && skip(g.dat[p])) ++p;
  if(p < end) {
   const Arc a= g.dat[p++];
   take(a);
   stk.emplace_back(x, in);
   x= a.to, in= a.id;
   continue;
  }
  ret.vertex[k]= x;
  if(stk.empty()) break;
  ret.edge[--k]= in;
  x= stk.back().first, in= stk.back().second, stk.pop_back();
 }
 if(k != 0) return std::nullopt;  // 始点から届かない辺がある
 return ret;
}
}  // namespace euler_trail_internal
// 有向グラフ。辺 i は es[i] の [0] から [1] へ向かう。
template <EdgeRange Es> std::optional<EulerTrail> euler_trail_directed(int n, const Es& es) {
 const int m= (int)es.size();
 assert(n >= 1);
 if(m == 0) return EulerTrail{{0}, {}};
 std::vector<int> d(n, 0);  // 出次数 - 入次数
 for(const auto& [u, v]: es) {
  assert(0 <= u && u < n && 0 <= v && v < n);
  ++d[u], --d[v];
 }
 int s= -1, t= -1;
 for(int v= 0; v < n; ++v)
  if(d[v] == 1) {
   if(s != -1) return std::nullopt;
   s= v;
  } else if(d[v] == -1) {
   if(t != -1) return std::nullopt;
   t= v;
  } else if(d[v] != 0) return std::nullopt;
 if((s == -1) != (t == -1)) return std::nullopt;
 const CSR<Arc> g= adjacency_arc(n, es, Dir::forward);
 if(s == -1)
  for(int v= 0; v < n; ++v)
   if(g.start[v] != g.start[v + 1]) {
    s= v;
    break;
   }
 return euler_trail_internal::walk(g, m, s, [](const Arc&) { return false; }, [](const Arc&) {});
}
// 無向グラフ。辺 i は es[i] の [0] と [1] を結ぶ。
template <EdgeRange Es> std::optional<EulerTrail> euler_trail_undirected(int n, const Es& es) {
 const int m= (int)es.size();
 assert(n >= 1);
 if(m == 0) return EulerTrail{{0}, {}};
 // 両向きの (行き先, 辺の番号)。次数は start の差で引く。
 const CSR<Arc> g= adjacency_arc(n, es, Dir::both);
 int s= -1, odd= 0;
 for(int v= 0; v < n; ++v)
  if((g.start[v + 1] - g.start[v]) & 1) ++odd, s= v;
 if(odd != 0 && odd != 2) return std::nullopt;
 if(odd == 0)
  for(int v= 0; v < n; ++v)
   if(g.start[v] != g.start[v + 1]) {
    s= v;
    break;
   }
 std::vector<char> used(m, 0);
 return euler_trail_internal::walk(g, m, s, [&](const Arc& a) { return used[a.id] != 0; }, [&](const Arc& a) { used[a.id]= 1; });
}
