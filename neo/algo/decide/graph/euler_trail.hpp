#pragma once
#include <cassert>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// Euler 路 (オイラー路)。すべての辺をちょうど 1 回ずつ通る歩行で、始点と終点が違ってもよい (閉路でもよい)。
// euler_trail_directed(n, es) は有向辺の並びを受け、euler_trail_undirected(n, es) は無向辺の並びを受ける。
// どちらも、Euler 路があれば頂点の列 (長さ m + 1) と辺の番号の列 (長さ m) を返し、無ければ std::nullopt を返す。
// 辺は es の番号で返す。多重辺、自己ループがあってよい。
//
// 判定と構成は Hierholzer の方法。まず次数を見て、有向なら (出次数 - 入次数) が +1 の頂点が高々 1 つ、-1 の
// 頂点が高々 1 つで、ほかは 0 であることを確かめる (どちらも無ければ、辺のある頂点をどれでも始点にする)。
// 無向なら奇数の次数の頂点が 0 個か 2 個であることを確かめる。次に、辺のある頂点が始点から (向きを無視して)
// すべて届くことを確かめる。そのうえで、行きがけの深さ優先で辺を 1 本ずつ使い、行き止まりから戻りながら
// 頂点を積むと、積んだ順を逆にしたものが Euler 路になる。O(n + m)。
struct EulerTrail {
 std::vector<int> vertex;  // 長さ m + 1。vertex[i] から vertex[i + 1] へ辺 edge[i] で進む
 std::vector<int> edge;    // 長さ m。辺の番号
};
// 有向グラフ。辺 i は es[i] の [0] から [1] へ向かう。
template <EdgeRange Es> std::optional<EulerTrail> euler_trail_directed(int n, const Es& es) {
 const int m= (int)es.size();
 assert(n >= 1);
 if(m == 0) return EulerTrail{{0}, {}};
 std::vector<int> out(n, 0), in(n, 0), head(n, -1), nxt(m);
 for(int i= 0; i < m; ++i) {
  const auto& [u, v]= es[i];
  assert(0 <= u && u < n && 0 <= v && v < n);
  ++out[u], ++in[v], nxt[i]= head[u], head[u]= i;
 }
 int s= -1, t= -1;
 for(int v= 0; v < n; ++v) {
  const int d= out[v] - in[v];
  if(d == 1) {
   if(s != -1) return std::nullopt;
   s= v;
  } else if(d == -1) {
   if(t != -1) return std::nullopt;
   t= v;
  } else if(d != 0) return std::nullopt;
 }
 if((s == -1) != (t == -1)) return std::nullopt;
 if(s == -1)
  for(int v= 0; v < n; ++v)
   if(out[v]) {
    s= v;
    break;
   }
 // 辺のある頂点がすべて s から (向きを無視して) 届くこと。
 {
  std::vector<int> h2(n, -1), n2(2 * m), t2(2 * m);
  for(int i= 0; i < m; ++i) {
   const auto& [u, v]= es[i];
   t2[2 * i]= v, n2[2 * i]= h2[u], h2[u]= 2 * i;
   t2[2 * i + 1]= u, n2[2 * i + 1]= h2[v], h2[v]= 2 * i + 1;
  }
  std::vector<char> seen(n, 0);
  std::vector<int> q{s};
  seen[s]= 1;
  for(size_t qi= 0; qi < q.size(); ++qi)
   for(int x= h2[q[qi]]; x != -1; x= n2[x])
    if(!seen[t2[x]]) seen[t2[x]]= 1, q.push_back(t2[x]);
  for(int v= 0; v < n; ++v)
   if((out[v] || in[v]) && !seen[v]) return std::nullopt;
 }
 auto target= [&](int e) {
  const auto& [a, b]= es[e];
  return b;
 };
 std::vector<int> ptr= head;
 std::vector<std::pair<int, int>> stk;  // (頂点, その頂点へ入ってきた辺)
 stk.reserve(m + 1);
 stk.emplace_back(s, -1);
 std::vector<int> ov, oe;
 ov.reserve(m + 1), oe.reserve(m);
 while(!stk.empty()) {
  const int x= stk.back().first;
  int& p= ptr[x];
  if(p != -1) {
   const int e= p;
   p= nxt[e], stk.emplace_back(target(e), e);
  } else {
   ov.push_back(x);
   if(const int e= stk.back().second; e != -1) oe.push_back(e);
   stk.pop_back();
  }
 }
 if((int)ov.size() != m + 1) return std::nullopt;
 EulerTrail ret;
 ret.vertex.assign(ov.rbegin(), ov.rend());
 ret.edge.assign(oe.rbegin(), oe.rend());
 return ret;
}
// 無向グラフ。辺 i は es[i] の [0] と [1] を結ぶ。
template <EdgeRange Es> std::optional<EulerTrail> euler_trail_undirected(int n, const Es& es) {
 const int m= (int)es.size();
 assert(n >= 1);
 if(m == 0) return EulerTrail{{0}, {}};
 std::vector<int> deg(n, 0), head(n, -1), nxt(2 * m), to(2 * m), eid(2 * m);
 for(int i= 0; i < m; ++i) {
  const auto& [u0, v0]= es[i];
  assert(0 <= u0 && u0 < n && 0 <= v0 && v0 < n);
  ++deg[u0], ++deg[v0];
  to[2 * i]= v0, eid[2 * i]= i, nxt[2 * i]= head[u0], head[u0]= 2 * i;
  to[2 * i + 1]= u0, eid[2 * i + 1]= i, nxt[2 * i + 1]= head[v0], head[v0]= 2 * i + 1;
 }
 int s= -1, odd= 0;
 for(int v= 0; v < n; ++v)
  if(deg[v] & 1) ++odd, s= v;
 if(odd != 0 && odd != 2) return std::nullopt;
 if(odd == 0)
  for(int v= 0; v < n; ++v)
   if(deg[v]) {
    s= v;
    break;
   }
 // 辺のある頂点がすべて s から届くこと。
 {
  std::vector<char> seen(n, 0);
  std::vector<int> q{s};
  seen[s]= 1;
  for(size_t qi= 0; qi < q.size(); ++qi)
   for(int e= head[q[qi]]; e != -1; e= nxt[e])
    if(!seen[to[e]]) seen[to[e]]= 1, q.push_back(to[e]);
  for(int v= 0; v < n; ++v)
   if(deg[v] && !seen[v]) return std::nullopt;
 }
 std::vector<char> used(m, 0);
 std::vector<int> ptr= head;
 std::vector<std::pair<int, int>> stk;  // (頂点, その頂点へ入ってきた辺)
 stk.reserve(m + 1);
 stk.emplace_back(s, -1);
 std::vector<int> ov, oe;
 ov.reserve(m + 1), oe.reserve(m);
 while(!stk.empty()) {
  const int x= stk.back().first;
  int& p= ptr[x];
  while(p != -1 && used[eid[p]]) p= nxt[p];
  if(p != -1) {
   const int e= p;
   p= nxt[e], used[eid[e]]= 1, stk.emplace_back(to[e], eid[e]);
  } else {
   ov.push_back(x);
   if(const int e= stk.back().second; e != -1) oe.push_back(e);
   stk.pop_back();
  }
 }
 if((int)ov.size() != m + 1) return std::nullopt;
 EulerTrail ret;
 ret.vertex.assign(ov.rbegin(), ov.rend());
 ret.edge.assign(oe.rbegin(), oe.rend());
 return ret;
}
