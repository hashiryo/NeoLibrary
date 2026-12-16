#pragma once
// 二部判定のオンライン版。二重被覆 (各頂点 v を v と v + n の 2 枚に分け、辺 (u, v) の代わりに (u, v + n) と
// (u + n, v) の 2 本を張ったグラフ) を持ち、二部でない連結成分の数を 1 つの整数で数える。
// 元のグラフの各連結成分は、二部なら二重被覆で 2 つの成分に分かれ、二部でなければ 1 つの成分になる。
// だから二重被覆の成分の数 C と元の連結成分の数 P と二部でない成分の数 O の間には C = 2P - O が成り立ち、
// O は二重被覆の成分の数の変化から更新できる。元のグラフの自己ループ (v, v) は、二重被覆で (v, v + n) の
// 平行な 2 本になり、2 つの成分を 1 つに縮めるので、その頂点の成分は二部でなくなる。
//   RandomizedOnlineDynamicBipartiteness f(n);
//   int id = f.link(u, v);      // 辺 (u, v) を足し、辺の番号 (link した順に 0 から) を返す。平行辺と自己ループもよい
//   f.cut(id);                  // 辺の番号 id の辺を消す。生きている辺を指すこと
//   f.cut(u, v);                // 生きている辺 (u, v) のうち、最後に link したものを消す
//   bool b = f.bipartite();     // その時点でグラフ全体が二部かをその場で返す (二部でない成分の数が 0 か)
//   bool c = f.bipartite(v);    // v の連結成分が二部か (二重被覆で v と v + n がつながっていないか)
// 正しさと計算量は土台の RandomizedOnlineDynamicConnectivity から受け継ぐ。正しさは確率つき (1 回の判定で
// 2^-64 ほど) で、最悪計算量の保証は無い。1 回の link と cut で、二重被覆の 2 本を足し引きする。
// 辺の番号は元のグラフの辺ごとに 0 から振り、二重被覆の 2 本は裏で持つ。
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/ds/hash/HashMap.hpp"
#include "neo/base/ds/tree/RandomizedOnlineDynamicConnectivity.hpp"

class RandomizedOnlineDynamicBipartiteness {
 RandomizedOnlineDynamicConnectivity<> cover_;
 int n_= 0;
 int odd_= 0;  // 二部でない連結成分の数
 std::vector<int> eu_, ev_, cid0_, cid1_;  // cover_ に振られた辺の番号
 std::vector<int> prev_, next_;  // 同じ端点の組で、1 つ前 (古い) と 1 つ後 (新しい) に link した生きている辺。-1 は無し
 std::vector<char> removed_;  // cut で消したか。二度消しを assert で見るため
 HashMap<int> head_;  // 2 つの頂点の組から、その組で最後に link した辺 (無ければ -1)
 static unsigned long long key_of(int u, int v) {
  if (u > v) std::swap(u, v);
  return (unsigned long long)(unsigned)u << 32 | (unsigned)v;
 }

 public:
 explicit RandomizedOnlineDynamicBipartiteness(int n= 0): cover_(2 * n), n_(n) {}
 int size() const { return n_; }
 // 辺 (u, v) を足し、辺の番号 (link した順に 0 から) を返す。平行辺と自己ループもよい。
 int link(int u, int v) {
  assert(0 <= u && u < n_ && 0 <= v && v < n_);
  const int id= int(eu_.size());
  eu_.push_back(u), ev_.push_back(v);
  // 足す前の u の成分が二部でないか。二重被覆で u と u + n がつながっていれば、二部でない。
  const bool b= cover_.connected(u, u + n_);
  const int c0= cover_.component_count();
  cid0_.push_back(cover_.link(u, v + n_));
  cid1_.push_back(cover_.link(u + n_, v));
  // 二重被覆の成分の数の変化 d は 0、-1、-2 のどれか。d = -1 のときだけ、二部でない成分の数が変わる。
  // b なら二部でない 2 つの成分がつながって 1 つ減り、b でなければ二部の成分に奇閉路ができて 1 増える。
  if (cover_.component_count() - c0 == -1) odd_+= b ? -1 : 1;
  const unsigned long long k= key_of(u, v);
  const int h= head_.get(k, -1);
  prev_.push_back(h), next_.push_back(-1), removed_.push_back(0);
  if (h >= 0) next_[h]= id;
  head_.set(k, id);
  return id;
 }
 // 辺の番号 id の辺を消す。生きている辺を指すこと。消した辺をもう一度消すことと、範囲の外の番号は前提の違反。
 void cut(int id) {
  assert(0 <= id && id < int(eu_.size()));
  assert(!removed_[id]);
  removed_[id]= 1;
  const int o= prev_[id], nw= next_[id];
  if (nw >= 0) prev_[nw]= o;
  else head_.set(key_of(eu_[id], ev_[id]), o);
  if (o >= 0) next_[o]= nw;
  prev_[id]= next_[id]= -1;
  const int c0= cover_.component_count();
  const bool t0= cover_.is_tree_edge(cid0_[id]), t1= cover_.is_tree_edge(cid1_[id]);
  // その時点で木でない方を先に消す。木の辺を先に消すと、代わりの辺としてもう 1 本が見つかるまで
  // 大きい側を歩く。2 本とも木の辺か、2 本とも木でないときは順を問わない。
  if (t1 && !t0) {
   cover_.cut(cid1_[id]);
   cover_.cut(cid0_[id]);
  } else {
   cover_.cut(cid0_[id]);
   cover_.cut(cid1_[id]);
  }
  // 二重被覆の成分の数の変化 d は 0、+1、+2 のどれか。d = +1 のときだけ、二部でない成分の数が変わる。
  // 消したあとに u と u + n がつながっていれば、u の成分は二部でないまま 2 つに分かれた (1 増える)。
  // つながっていなければ、u の成分は二部に戻った (1 減る)。
  if (cover_.component_count() - c0 == 1) {
   if (cover_.connected(eu_[id], eu_[id] + n_)) ++odd_;
   else --odd_;
  }
 }
 // 生きている辺 (u, v) のうち、最後に link したものを消す。生きている辺が無いときは前提の違反。
 void cut(int u, int v) {
  assert(0 <= u && u < n_ && 0 <= v && v < n_);
  const int id= head_.get(key_of(u, v), -1);
  assert(id >= 0);
  cut(id);
 }
 // その時点でグラフ全体が二部グラフか。二部でない成分の数が 0 かを見るだけなので O(1)。
 bool bipartite() const { return odd_ == 0; }
 // 頂点 v の連結成分が二部グラフか。二重被覆で v と v + n がつながっていなければ二部。
 bool bipartite(int v) {
  assert(0 <= v && v < n_);
  return !cover_.connected(v, v + n_);
 }
};
