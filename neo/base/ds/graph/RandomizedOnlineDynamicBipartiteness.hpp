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
// 正しさと計算量は土台の OnlineDynamicConnectivity から受け継ぐ。1 回の link と cut で、二重被覆の 2 本を足し引きし、
// 償却 O(log^2 n)。誤る確率は木の辺の cut 1 回あたり 2^-64 の (辺の数) 倍ほど。
#include <cassert>
#include <vector>
#include "neo/base/ds/tree/OnlineDynamicConnectivity.hpp"

class RandomizedOnlineDynamicBipartiteness {
 OnlineDynamicConnectivity<> cover_;  // 辺 id の 2 本は、番号が 2 id と 2 id + 1
 int n_, odd_= 0;                     // odd_ は二部でない連結成分の数
 std::vector<int> eu_;                // 辺の端点の一方

 public:
 explicit RandomizedOnlineDynamicBipartiteness(int n= 0): cover_(2 * n), n_(n) {}
 int size() const { return n_; }
 // 辺 (u, v) を足し、辺の番号 (link した順に 0 から) を返す。平行辺と自己ループもよい。
 int link(int u, int v) {
  assert(0 <= u && u < n_ && 0 <= v && v < n_);
  // 足す前の u の成分が二部でないか。二重被覆で u と u + n がつながっていれば、二部でない。
  const bool b= cover_.connected(u, u + n_);
  const int c0= cover_.component_count(), id= int(eu_.size());
  cover_.link(u, v + n_), cover_.link(u + n_, v), eu_.push_back(u);
  // 二重被覆の成分の数の変化 d は 0、-1、-2 のどれか。d = -1 のときだけ、二部でない成分の数が変わる。
  // b なら二部でない 2 つの成分がつながって 1 つ減り、b でなければ二部の成分に奇閉路ができて 1 増える。
  if(cover_.component_count() - c0 == -1) odd_+= b ? -1 : 1;
  return id;
 }
 // 辺の番号 id の辺を消す。生きている辺を指すこと。消した辺をもう一度消すことと、範囲の外の番号は前提の違反。
 void cut(int id) {
  assert(0 <= id && id < int(eu_.size()));
  const int c0= cover_.component_count(), u= eu_[id];
  // 片方だけが木の辺なら、木でない方を先に消す (代わりの辺として森に入って、また切ることが無くなる)。
  const int s= cover_.is_tree_edge(2 * id) && !cover_.is_tree_edge(2 * id + 1);
  cover_.cut(2 * id + s), cover_.cut(2 * id + !s);
  // 二重被覆の成分の数の変化 d は 0、+1、+2 のどれか。d = +1 のときだけ、二部でない成分の数が変わる。
  // 消したあとに u と u + n がつながっていれば、u の成分は二部でないまま 2 つに分かれた (1 増える)。
  // つながっていなければ、u の成分は二部に戻った (1 減る)。
  if(cover_.component_count() - c0 == 1) odd_+= cover_.connected(u, u + n_) ? 1 : -1;
 }
 // 生きている辺 (u, v) のうち、最後に link したものを消す。生きている辺が無いときは前提の違反。
 void cut(int u, int v) {
  assert(0 <= u && u < n_ && 0 <= v && v < n_);
  const int e= cover_.find_edge(u, v + n_);
  assert(e >= 0);
  cut(e / 2);
 }
 // その時点でグラフ全体が二部グラフか。二部でない成分の数が 0 かを見るだけなので O(1)。
 bool bipartite() const { return odd_ == 0; }
 // 頂点 v の連結成分が二部グラフか。二重被覆で v と v + n がつながっていなければ二部。
 bool bipartite(int v) {
  assert(0 <= v && v < n_);
  return !cover_.connected(v, v + n_);
 }
};
