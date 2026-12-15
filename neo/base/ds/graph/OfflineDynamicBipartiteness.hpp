#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/ds/set/UndoablePotentializedUnionFind.hpp"
// 全動的二部判定のオフライン版。無向の辺を足したり消したりしながら、その時点のグラフが二部グラフかを答える。
// 操作を先に全部積んでから solve を 1 回呼ぶ。solve は問いの時刻だけを軸に取り直し、各辺の生きている区間を
// 時刻のセグ木に載せ、偶奇 (色) つきで戻せる union-find で分割統治する。
//   OfflineDynamicBipartiteness f(n);
//   int id = f.link(u, v);  // 辺 (u, v) を足し、辺の番号 (link した順に 0 から) を返す。平行辺と自己ループもよい
//   f.cut(id);              // 辺の番号 id の辺を消す。生きている辺を指すこと
//   f.cut(u, v);            // 生きている辺 (u, v) のうち、最後に link したものを消す
//   f.query();              // その時点でグラフ全体が二部グラフかを記録する
//   std::vector<char> ans = f.solve();  // query の答えを積んだ順に返す。1 なら二部、0 なら二部でない
// cut(id) と cut(u, v) は混ぜてよい。cut(u, v) は、cut(id) で消した辺を選ばず、その組で生きている辺のうち最後に
// link したものを消す。消した辺の番号をもう一度消すことと、範囲の外の番号は前提の違反 (デバッグでは assert で止まる)。
// 自己ループは同じ頂点の色が違うことを課すので、1 本でも生きている時点は二部でない。平行辺は辺の番号で区別する。
// 問いは「その時点のグラフ全体が二部グラフか」だけ。同じ成分の 2 頂点の色が同じかを聞く口は、使う問題が
// 決まってから足す (答えの型が 2 通りに分かれるため)。
//
// 中身: 操作を先頭から再生して、各辺の生きている操作の区間 [link の次の操作, cut の操作) を作り、問いの
// 時刻だけを軸に詰め直して、区間を時刻のセグ木の節に配る。セグ木を DFS し、節に入るときに辺を偶奇つきの
// union-find に足し、同じ色どうしを結ぶ辺 (奇閉路を作る辺) が出たら目印の頂点につなぎ、節を出るときに戻す。
// 葉で目印の頂点が孤立していれば二部と答える。辺の生きている区間は solve の中で ops_ から作り直すので、
// solve を 2 回呼んでも状態が残らない。
// 時間の上のセグ木は engine/query/offline_lifetimes と同じ形だが、ds/ からは engine/ を読めないので、ここに書いている。
// offline_lifetimes に載せる形も試したが、節から要素の配列を 1 回多くたどるぶん 1 割から 2 割遅く、記憶も増えた。
namespace offline_dynamic_bipartite_internal {
// 2 つの頂点の組から、その組で最後に link した辺を引く表。開番地法で、消さないので墓標が要らない。
class PairTable {
 static constexpr unsigned long long kEmpty= ~0ull;
 std::vector<unsigned long long> keys= std::vector<unsigned long long>(4, kEmpty);
 std::vector<int> vals= std::vector<int>(4, -1);
 std::size_t mask= 3, shift= 62, count= 0;
 std::size_t slot(unsigned long long k) const { return std::size_t((k * 0x9E3779B97F4A7C15ull) >> shift); }
 void rehash() {
  std::vector<unsigned long long> old_keys;
  std::vector<int> old_vals;
  old_keys.swap(keys), old_vals.swap(vals);
  const std::size_t cap= (mask + 1) << 1;
  --shift, mask= cap - 1, count= 0;
  keys.assign(cap, kEmpty), vals.assign(cap, -1);
  for (std::size_t i= 0; i < old_keys.size(); ++i)
   if (old_keys[i] != kEmpty) set(old_keys[i], old_vals[i]);
 }

 public:
 // 組の先頭 (最後に link した辺)。無ければ -1。
 int get(unsigned long long k) const {
  for (std::size_t h= slot(k);; h= (h + 1) & mask) {
   if (keys[h] == k) return vals[h];
   if (keys[h] == kEmpty) return -1;
  }
 }
 // 組の先頭を v にする。組が無ければ足す。
 void set(unsigned long long k, int v) {
  if ((count + 1) * 2 > mask + 1) rehash();
  std::size_t h= slot(k);
  while (keys[h] != kEmpty && keys[h] != k) h= (h + 1) & mask;
  if (keys[h] == kEmpty) keys[h]= k, ++count;
  vals[h]= v;
 }
};
// 偶奇 (2 色の塗り分け) つきで戻せる union-find の上に、グラフ全体が二部かを引く口を足す。
// 2 頂点の色が違うことを課していき、同じ色どうしを結ぶ辺 (奇閉路を作る辺) が出たら、その端点を
// 色 0 で目印の頂点につなぐ。目印の頂点が孤立していれば、どの成分にも奇閉路が無い。
// 目印の頂点は union-find の普通の頂点なので、rollback だけで「奇閉路があったか」も一緒に戻る。
class ParityDsu {
 UndoablePotentializedUnionFind<bool> uf_;
 int marker_;
 public:
 explicit ParityDsu(int n= 0): uf_(n + 1), marker_(n) {}
 [[gnu::always_inline]] int time() const { return uf_.time(); }
 [[gnu::always_inline]] void rollback(int t) { uf_.rollback(t); }
 // 頂点 u と v の色が違うことを課す。矛盾したら (奇閉路を作ったら) 目印につなぐ。
 [[gnu::always_inline]] void add(int u, int v) {
  if (uf_.unite(u, v, true) == 2) uf_.unite(u, marker_, false);
 }
 [[gnu::always_inline]] bool bipartite() const { return uf_.size(marker_) == 1; }
};
}  // namespace offline_dynamic_bipartite_internal
class OfflineDynamicBipartiteness {
 struct Op {
  unsigned kind;  // 0: link(id), 1: cut(id), 2: query
  int id;
 };
 int n_= 0;
 std::vector<int> eu_, ev_, prev_, next_;  // 同じ端点の組で、1 つ前 (古い) と 1 つ後 (新しい) に link した生きている辺。-1 は無し
 std::vector<int> link_op_, cut_op_;  // 辺を link した操作の番号と、cut した操作の番号 (消していなければ -1)
 std::vector<char> removed_;  // cut で消したか。二度消しを assert で見るため
 std::vector<Op> ops_;
 offline_dynamic_bipartite_internal::PairTable head_;
 static unsigned long long key_of(int u, int v) {
  if (u > v) std::swap(u, v);
  return (unsigned long long)(unsigned)u << 32 | (unsigned)v;
 }

 public:
 explicit OfflineDynamicBipartiteness(int n= 0): n_(n) {}
 int size() const { return n_; }
 // 辺 (u, v) を足し、辺の番号 (link した順に 0 から) を返す。平行辺と自己ループもよい。
 int link(int u, int v) {
  assert(0 <= u && u < n_ && 0 <= v && v < n_);
  const unsigned long long k= key_of(u, v);
  const int id= int(eu_.size()), h= head_.get(k);
  eu_.push_back(u), ev_.push_back(v), link_op_.push_back(int(ops_.size())), cut_op_.push_back(-1), removed_.push_back(0);
  prev_.push_back(h), next_.push_back(-1);
  if (h >= 0) next_[h]= id;
  head_.set(k, id);
  ops_.push_back({0u, id});
  return id;
 }
 // 辺の番号 id の辺を消す。生きている辺を指すこと。消した辺をもう一度消すことと、範囲の外の番号は前提の違反。
 void cut(int id) {
  assert(0 <= id && id < int(eu_.size()));
  assert(!removed_[id]);
  removed_[id]= 1, cut_op_[id]= int(ops_.size());
  const int o= prev_[id], nw= next_[id];
  if (nw >= 0) prev_[nw]= o;
  else head_.set(key_of(eu_[id], ev_[id]), o);
  if (o >= 0) next_[o]= nw;
  prev_[id]= next_[id]= -1;
  ops_.push_back({1u, id});
 }
 // 生きている辺 (u, v) のうち、最後に link したものを消す。生きている辺が無いときは前提の違反。
 void cut(int u, int v) {
  const unsigned long long k= key_of(u, v);
  const int id= head_.get(k);
  assert(id >= 0);
  cut(id);
 }
 // その時点でグラフ全体が二部グラフかを記録する。
 void query() { ops_.push_back({2u, 0}); }
 // 積んだ操作を先頭から再生し、query の答えを積んだ順に返す。1 なら二部、0 なら二部でない。
 std::vector<char> solve() {
  std::vector<char> ans;
  const int qop= int(ops_.size());
  // 問いの時刻 (操作の番号) を集める。時刻の軸は問いの番号に詰め直す。
  std::vector<int> qtime;
  qtime.reserve(std::size_t(qop));
  for (int i= 0; i < qop; ++i)
   if (ops_[i].kind == 2) qtime.push_back(i);
  const int m= int(qtime.size());
  if (m == 0) return ans;
  ans.assign(std::size_t(m), 0);
  // 操作の番号 t 以上の最初の問いの番号。
  std::vector<int> first_ge(std::size_t(qop) + 1);
  {
   int i= m;
   for (int t= qop; t-- > 0;) {
    while (i > 0 && qtime[i - 1] == t) --i;
    first_ge[t]= i;
   }
   first_ge[qop]= m;
  }
  // 辺の生きている区間 [link の次の操作, cut の操作) を、問いの番号の区間 [ib, ie) に直す。
  // どの問いの時刻にも生きていない辺は落とす。
  const int e= int(eu_.size());
  std::vector<int> ib(std::size_t(e), 0), ie(std::size_t(e), 0), alive;
  alive.reserve(std::size_t(e));
  for (int id= 0; id < e; ++id) {
   const int b= first_ge[link_op_[id] + 1];
   const int c= first_ge[cut_op_[id] >= 0 ? cut_op_[id] : qop];
   ib[id]= b, ie[id]= c;
   if (b < c) alive.push_back(id);
  }
  int size= 1;
  while (size < m) size<<= 1;
  const int nodes= 2 * size;
  // 各辺を、覆う節 (高々 2 log2(size) 個) に 1 個ずつ配る。まず節ごとの数を数え、前詰めの位置を出す。
  std::vector<int> cnt(std::size_t(nodes), 0);
  for (const int id : alive) {
   int l= ib[id] + size, r= ie[id] + size;
   while (l < r) {
    if (l & 1) ++cnt[l++];
    if (r & 1) ++cnt[--r];
    l>>= 1, r>>= 1;
   }
  }
  std::vector<int> start(std::size_t(nodes) + 1, 0);
  for (int v= 0; v < nodes; ++v) start[v + 1]= start[v] + cnt[v];
  std::vector<int> bucket(std::size_t(start[nodes]), 0);
  {
   std::vector<int> cur(start.begin(), start.end() - 1);
   for (const int id : alive) {
    int l= ib[id] + size, r= ie[id] + size;
    while (l < r) {
     if (l & 1) bucket[cur[l]++]= id, ++l;
     if (r & 1) bucket[cur[--r]++]= id;
     l>>= 1, r>>= 1;
    }
   }
  }
  // DFS。節に入るときに辺を足し、出るときに節に入る前まで戻す。幅が 1 の節 (葉) で答える。
  offline_dynamic_bipartite_internal::ParityDsu dsu(n_);
  auto dfs= [&](auto&& self, int v, int lo, int hi) -> void {
   const int t= dsu.time();
   for (int k= start[v]; k < start[v + 1]; ++k) dsu.add(eu_[bucket[k]], ev_[bucket[k]]);
   if (v >= size) {
    if (lo < m) ans[lo]= dsu.bipartite();
   } else {
    const int mid= (lo + hi) >> 1;
    self(self, 2 * v, lo, mid);
    self(self, 2 * v + 1, mid, hi);
   }
   dsu.rollback(t);
  };
  dfs(dfs, 1, 0, size);
  return ans;
 }
};
