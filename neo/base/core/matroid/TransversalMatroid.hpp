#pragma once
#include <algorithm>
#include <cstddef>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/graph/adjacency.hpp"
// 横断マトロイド。左の頂点 l 個、右の頂点 r 個の二部グラフで、左の頂点の集合のうちマッチングで覆えるものを独立とする
// (要素は左の頂点)。build は前のマッチングのうち I に残る組を残し、I の空いた頂点から増加路を探して覆い直す。そのあと、
// 空いた右の頂点から交互路を逆にたどって、空いた右の頂点へ届く右の頂点 (good) に印を付ける。can_add(x) は x の隣に
// good があるか。circuit は x から交互路を幅優先でたどり、届いた右の頂点の相手 (I の要素) を列挙する。
class TransversalMatroid {
 int l_, r_;
 std::vector<int> ls_, la_, rs_, ra_, ml_, mr_, q_, par_;
 std::vector<char> in_, good_;
 std::vector<unsigned> vis_;
 unsigned tag_= 0;
 bool augment(int s) {
  ++tag_;
  q_.assign(1, s);
  for(size_t h= 0; h < q_.size(); ++h) {
   const int u= q_[h];
   for(int k= ls_[u]; k < ls_[u + 1]; ++k) {
    const int r= la_[k];
    if(vis_[r] == tag_) continue;
    vis_[r]= tag_, par_[r]= u;
    if(mr_[r] < 0) {
     for(int c= r; c >= 0;) {
      const int a= par_[c], nc= ml_[a];
      ml_[a]= c, mr_[c]= a, c= nc;
     }
     return true;
    }
    q_.push_back(mr_[r]);
   }
  }
  return false;
 }
public:
 template <EdgeRange Es> TransversalMatroid(int l, int r, const Es& edges): l_(l), r_(r), ls_(l + 1), rs_(r + 1), ml_(l, -1), mr_(r, -1), par_(r), in_(l), good_(r), vis_(r, 0) {
  la_.resize(edges.size()), ra_.resize(edges.size());
  build_csr<Dir::forward, int>(l, edges, [](std::size_t, int, int to) { return to; }, ls_.data(), la_.data());
  build_csr<Dir::backward, int>(r, edges, [](std::size_t, int, int to) { return to; }, rs_.data(), ra_.data());
 }
 int size() const { return l_; }
 void build(const std::vector<int>& I) {
  std::fill(in_.begin(), in_.end(), 0);
  for(int y: I) in_[y]= 1;
  for(int a= 0; a < l_; ++a)
   if(!in_[a] && ml_[a] >= 0) mr_[ml_[a]]= -1, ml_[a]= -1;
  for(int y: I)
   if(ml_[y] < 0) augment(y);
  std::fill(good_.begin(), good_.end(), 0);
  q_.clear();
  for(int r= 0; r < r_; ++r)
   if(mr_[r] < 0) good_[r]= 1, q_.push_back(r);
  for(size_t h= 0; h < q_.size(); ++h)
   for(int k= rs_[q_[h]]; k < rs_[q_[h] + 1]; ++k)
    if(const int a= ra_[k]; ml_[a] >= 0 && !good_[ml_[a]]) good_[ml_[a]]= 1, q_.push_back(ml_[a]);
 }
 bool can_add(int x) const {
  for(int k= ls_[x]; k < ls_[x + 1]; ++k)
   if(good_[la_[k]]) return true;
  return false;
 }
 template <class F> void circuit(int x, F&& f) {
  ++tag_;
  q_.assign(1, x);
  for(size_t h= 0; h < q_.size(); ++h)
   for(int k= ls_[q_[h]]; k < ls_[q_[h] + 1]; ++k)
    if(const int r= la_[k]; vis_[r] != tag_) vis_[r]= tag_, f(mr_[r]), q_.push_back(mr_[r]);
 }
};
