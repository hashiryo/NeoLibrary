#pragma once
#include <algorithm>
#include <array>
#include <vector>
#include "neo/base/ds/graph/EdgeRange.hpp"
// グラフ的マトロイド。build で森を根付き木にし、深さ、親への辺、オイラー順の入りと出を持つ。can_exchange は、y の下側の
// 頂点の部分木に x の両端のちょうど一方が入るかで O(1)。circuit は x の両端から深いほうを親へたどる。
class GraphicMatroid {
 int n_;
 std::vector<std::array<int, 2>> e_;
 std::vector<int> start_, adj_, comp_, dep_, pe_, pv_, tin_, tout_, it_, stk_;
 // add のあとの連結。comp_ の値 (成分の根) の上の Union-Find で、added_ のときだけ使う。
 std::vector<int> cu_;
 bool added_= false;
 // 受け取った辺の並びを、要素が int 2 つの array の列に写す。同じ型なら写しだけ。
 static std::vector<std::array<int, 2>> copied(const std::vector<std::array<int, 2>>& edges) { return edges; }
 template <EdgeRange Es> static std::vector<std::array<int, 2>> copied(const Es& edges) {
  std::vector<std::array<int, 2>> r;
  r.reserve(edges.size());
  for(const auto& [a, b]: edges) r.push_back({a, b});
  return r;
 }
 int cfind(int v) {
  while(cu_[v] != v) v= cu_[v]= cu_[cu_[v]];
  return v;
 }
public:
 template <EdgeRange Es> GraphicMatroid(int n, const Es& edges): n_(n), e_(copied(edges)), start_(n + 1), comp_(n), dep_(n), pe_(n), pv_(n), tin_(n), tout_(n), it_(n), cu_(n) {}
 int size() const { return e_.size(); }
 void build(const std::vector<int>& I) {
  added_= false;
  std::fill(start_.begin(), start_.end(), 0);
  for(int y: I) ++start_[e_[y][0] + 1], ++start_[e_[y][1] + 1];
  for(int v= 0; v < n_; ++v) start_[v + 1]+= start_[v];
  adj_.resize(2 * I.size());
  for(int v= 0; v < n_; ++v) it_[v]= start_[v];
  for(int y: I) adj_[it_[e_[y][0]]++]= y, adj_[it_[e_[y][1]]++]= y;
  std::fill(comp_.begin(), comp_.end(), -1);
  for(int r= 0, t= 0; r < n_; ++r) {
   if(comp_[r] >= 0) continue;
   comp_[r]= r, dep_[r]= 0, pe_[r]= -1, pv_[r]= -1, tin_[r]= t++, it_[r]= start_[r];
   stk_.assign(1, r);
   while(!stk_.empty()) {
    const int v= stk_.back();
    if(it_[v] == start_[v + 1]) {
     tout_[v]= t, stk_.pop_back();
     continue;
    }
    const int y= adj_[it_[v]++], u= e_[y][0] ^ e_[y][1] ^ v;
    if(comp_[u] >= 0) continue;
    comp_[u]= r, dep_[u]= dep_[v] + 1, pe_[u]= y, pv_[u]= v, tin_[u]= t++, it_[u]= start_[u];
    stk_.push_back(u);
   }
  }
 }
 [[gnu::always_inline]] bool can_add(int x) {
  if(!added_) return comp_[e_[x][0]] != comp_[e_[x][1]];
  return cfind(comp_[e_[x][0]]) != cfind(comp_[e_[x][1]]);
 }
 void add(int x) {
  if(!added_) {
   added_= true;
   for(int v= 0; v < n_; ++v) cu_[v]= v;
  }
  cu_[cfind(comp_[e_[x][0]])]= cfind(comp_[e_[x][1]]);
 }
 [[gnu::always_inline]] bool can_exchange(int y, int x) {
  if(can_add(x)) return true;
  const int c= dep_[e_[y][0]] > dep_[e_[y][1]] ? e_[y][0] : e_[y][1];
  auto inside= [&](int v) { return tin_[c] <= tin_[v] && tin_[v] < tout_[c]; };
  return inside(e_[x][0]) != inside(e_[x][1]);
 }
 template <class F> void circuit(int x, F&& f) const {
  int u= e_[x][0], v= e_[x][1];
  while(u != v) {
   if(dep_[u] < dep_[v]) std::swap(u, v);
   f(pe_[u]), u= pv_[u];
  }
 }
};
