#pragma once
#include <algorithm>
#include <array>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// グラフ的マトロイドの双対。辺の集合 I のうち、G から I を取り除いても連結成分の数が変わらないものを独立とする。build は
// G - I の DFS の森を作り、lowlink で橋を求め、オイラー順の入りと出を持つ。can_add(x) は x が G - I の橋でないこと。
// can_exchange(y, x) は、x が橋なら、x の下側の頂点の部分木に y の両端のちょうど一方が入るか。
class CographicMatroid {
 int n_;
 std::vector<std::array<int, 2>> e_;
 std::vector<int> start_, adj_, tin_, tout_, low_, pe_, it_, stk_, child_;
 std::vector<char> in_, bridge_;
 // 受け取った辺の並びを、要素が int 2 つの array の列に写す。同じ型なら写しだけ。
 static std::vector<std::array<int, 2>> copied(const std::vector<std::array<int, 2>>& edges) { return edges; }
 template <EdgeRange Es> static std::vector<std::array<int, 2>> copied(const Es& edges) {
  std::vector<std::array<int, 2>> r;
  r.reserve(edges.size());
  for(const auto& [a, b]: edges) r.push_back({a, b});
  return r;
 }
public:
 template <EdgeRange Es> CographicMatroid(int n, const Es& edges): n_(n), e_(copied(edges)), start_(n + 1), tin_(n), tout_(n), low_(n), pe_(n), it_(n), child_(edges.size()), in_(edges.size()), bridge_(edges.size()) {}
 int size() const { return e_.size(); }
 void build(const std::vector<int>& I) {
  std::fill(in_.begin(), in_.end(), 0);
  for(int y: I) in_[y]= 1;
  const int m= e_.size();
  std::fill(start_.begin(), start_.end(), 0);
  for(int x= 0; x < m; ++x)
   if(!in_[x]) ++start_[e_[x][0] + 1], ++start_[e_[x][1] + 1];
  for(int v= 0; v < n_; ++v) start_[v + 1]+= start_[v];
  adj_.resize(start_[n_]);
  for(int v= 0; v < n_; ++v) it_[v]= start_[v];
  for(int x= 0; x < m; ++x)
   if(!in_[x]) adj_[it_[e_[x][0]]++]= x, adj_[it_[e_[x][1]]++]= x;
  std::fill(bridge_.begin(), bridge_.end(), 0);
  std::fill(tin_.begin(), tin_.end(), -1);
  for(int r= 0, t= 0; r < n_; ++r) {
   if(tin_[r] >= 0) continue;
   tin_[r]= low_[r]= t++, pe_[r]= -1, it_[r]= start_[r];
   stk_.assign(1, r);
   while(!stk_.empty()) {
    const int v= stk_.back();
    if(it_[v] == start_[v + 1]) {
     tout_[v]= t, stk_.pop_back();
     if(pe_[v] >= 0) {
      const int p= e_[pe_[v]][0] ^ e_[pe_[v]][1] ^ v;
      low_[p]= std::min(low_[p], low_[v]);
      if(low_[v] > tin_[p]) bridge_[pe_[v]]= 1, child_[pe_[v]]= v;
     }
     continue;
    }
    const int x= adj_[it_[v]++];
    if(x == pe_[v]) continue;
    const int u= e_[x][0] ^ e_[x][1] ^ v;
    if(tin_[u] >= 0) low_[v]= std::min(low_[v], tin_[u]);
    else tin_[u]= low_[u]= t++, pe_[u]= x, it_[u]= start_[u], stk_.push_back(u);
   }
  }
 }
 [[gnu::always_inline]] bool can_add(int x) const { return !bridge_[x]; }
 [[gnu::always_inline]] bool can_exchange(int y, int x) const {
  if(!bridge_[x]) return true;
  const int c= child_[x];
  auto inside= [&](int v) { return tin_[c] <= tin_[v] && tin_[v] < tout_[c]; };
  return inside(e_[y][0]) != inside(e_[y][1]);
 }
};
