#pragma once
#include <algorithm>
#include <array>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// グラフ的マトロイド。build で森を根付き木にし、深さ、親への辺、オイラー順の入りと出を持つ。can_exchange は、y の下側の
// 頂点の部分木に x の両端のちょうど一方が入るかで O(1)。circuit は x の両端から深いほうを親へたどる。
// add と erase は森の辺を 1 本ずつ付け外しする。成分ごとに頂点を今の行きがけ順の双方向リスト (nxt_、prv_) で持ち、add は
// 小さいほうの成分を x の端点のほうで根に付け替えて歩き、erase は切り離す部分木を歩いて、成分の番号と並びを直す。
// オイラー順の区間 (tin_、tout_、can_exchange だけが使う) は、add のあと古くなるので、区間を使うときに並びと深さから
// 全部振り直す (dirty_)。erase のあとの区間は、成分をまたぐ比較しかしないので、古いままでよい。
class GraphicMatroid {
 int n_;
 std::vector<std::array<int, 2>> e_;
 std::vector<int> start_, adj_, comp_, dep_, pe_, pv_, tin_, tout_, it_, stk_;
 // 成分ごとの頂点の並び (今の森の行きがけ順)。comp_ の値 (成分の番号) で head_ と csz_ を引く。
 std::vector<int> head_, csz_, nxt_, prv_;
 // add で小さいほうの成分を付け替えるときの、隣接 (辺の番号つき) の一時置き場。
 std::vector<int> hlink_, lto_, lid_, lnk_;
 bool dirty_= false;
 // 受け取った辺の並びを、要素が int 2 つの array の列に写す。同じ型なら写しだけ。
 static std::vector<std::array<int, 2>> copied(const std::vector<std::array<int, 2>>& edges) { return edges; }
 template <EdgeRange Es> static std::vector<std::array<int, 2>> copied(const Es& edges) {
  std::vector<std::array<int, 2>> r;
  r.reserve(edges.size());
  for(const auto& [a, b]: edges) r.push_back({a, b});
  return r;
 }
 // 全部の成分の区間を [0, n) に振り直す。並びの順に tin_ を振り、深さのスタックで tout_ を決める。
 void renumber() {
  int t= 0;
  for(int id= 0; id < n_; ++id) {
   if(csz_[id] == 0) continue;
   stk_.clear();
   for(int w= head_[id]; w != -1; w= nxt_[w]) {
    while(!stk_.empty() && dep_[stk_.back()] >= dep_[w]) tout_[stk_.back()]= t, stk_.pop_back();
    tin_[w]= t++, stk_.push_back(w);
   }
   while(!stk_.empty()) tout_[stk_.back()]= t, stk_.pop_back();
  }
  dirty_= false;
 }
public:
 template <EdgeRange Es> GraphicMatroid(int n, const Es& edges): n_(n), e_(copied(edges)), start_(n + 1), comp_(n), dep_(n), pe_(n), pv_(n), tin_(n), tout_(n), it_(n), head_(n), csz_(n), nxt_(n), prv_(n), hlink_(n) {}
 int size() const { return e_.size(); }
 void build(const std::vector<int>& I) {
  std::fill(start_.begin(), start_.end(), 0);
  for(int y: I) ++start_[e_[y][0] + 1], ++start_[e_[y][1] + 1];
  for(int v= 0; v < n_; ++v) start_[v + 1]+= start_[v];
  adj_.resize(2 * I.size());
  for(int v= 0; v < n_; ++v) it_[v]= start_[v];
  for(int y: I) adj_[it_[e_[y][0]]++]= y, adj_[it_[e_[y][1]]++]= y;
  std::fill(comp_.begin(), comp_.end(), -1);
  std::fill(csz_.begin(), csz_.end(), 0);
  int last= -1;
  for(int r= 0, t= 0; r < n_; ++r) {
   if(comp_[r] >= 0) continue;
   comp_[r]= r, dep_[r]= 0, pe_[r]= -1, pv_[r]= -1, tin_[r]= t++, it_[r]= start_[r];
   head_[r]= r, prv_[r]= -1, nxt_[r]= -1, csz_[r]= 1, last= r;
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
    prv_[u]= last, nxt_[last]= u, nxt_[u]= -1, ++csz_[r], last= u;
    stk_.push_back(u);
   }
  }
  dirty_= false;
 }
 [[gnu::always_inline]] bool can_add(int x) const { return comp_[e_[x][0]] != comp_[e_[x][1]]; }
 // x を足す。x の両端の成分のうち小さいほう b を取り、x の b 側の端点 v を根に付け替えて、x の a 側の端点 u の最初の子に
 // する。b の頂点を歩いて隣接を作り、v から深さ優先で深さ、親への辺、成分の番号、並びを振り直す。区間は古くなるので、次に
 // can_exchange が呼ばれたときに振り直す。付けるのは小さいほうなので、歩く頂点の総数は O(n log n)。
 void add(int x) {
  int u= e_[x][0], v= e_[x][1];
  int a= comp_[u], b= comp_[v];
  if(csz_[a] < csz_[b]) std::swap(u, v), std::swap(a, b);
  const int sz= csz_[b];
  lnk_.resize(2 * sz), lto_.resize(2 * sz), lid_.resize(2 * sz);
  for(int w= head_[b]; w != -1; w= nxt_[w]) hlink_[w]= -1;
  // 根 (並びの頭) は親を持たない。切り離した成分の根には、前の親への辺が残っているので、飛ばす。
  for(int w= nxt_[head_[b]], ne= 0; w != -1; w= nxt_[w]) {
   const int p= pv_[w];
   const int y= pe_[w];
   lto_[ne]= p, lid_[ne]= y, lnk_[ne]= hlink_[w], hlink_[w]= ne;
   lto_[ne + 1]= w, lid_[ne + 1]= y, lnk_[ne + 1]= hlink_[p], hlink_[p]= ne + 1;
   ne+= 2;
  }
  int last= v;
  dep_[v]= dep_[u] + 1, comp_[v]= a, pv_[v]= u, pe_[v]= x, it_[v]= hlink_[v], prv_[v]= -1, nxt_[v]= -1;
  stk_.assign(1, v);
  while(!stk_.empty()) {
   const int cur= stk_.back();
   const int k= it_[cur];
   if(k < 0) {
    stk_.pop_back();
    continue;
   }
   it_[cur]= lnk_[k];
   const int w= lto_[k];
   if(comp_[w] == a) continue;
   dep_[w]= dep_[cur] + 1, comp_[w]= a, pv_[w]= cur, pe_[w]= lid_[k], it_[w]= hlink_[w];
   prv_[w]= last, nxt_[last]= w, nxt_[w]= -1, last= w;
   stk_.push_back(w);
  }
  const int nx= nxt_[u];
  nxt_[u]= v, prv_[v]= u, nxt_[last]= nx;
  if(nx != -1) prv_[nx]= last;
  csz_[a]+= sz, csz_[b]= 0;
  dirty_= true;
 }
 [[gnu::always_inline]] bool can_exchange(int y, int x) {
  if(can_add(x)) return true;
  if(dirty_) renumber();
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
 // x を外す。x の深いほうの端点 c の部分木を切り離す。c から、深さが c より大きい間だけ並びを歩いて、成分の番号を c に
 // する。c は根でないので、並びの頭でもない。区間と深さは部分木の中ではもとの相対のまま正しいので、触らない (区間は
 // 成分をまたぐ比較しかしないので、古くなっても答えは変わらない)。
 void erase(int x) {
  int u= e_[x][0], v= e_[x][1];
  const int c= dep_[u] > dep_[v] ? u : v, a= comp_[c];
  int w= nxt_[c], sz= 1, last= c;
  comp_[c]= c;
  while(w != -1 && dep_[w] > dep_[c]) comp_[w]= c, last= w, w= nxt_[w], ++sz;
  const int pr= prv_[c];
  nxt_[pr]= w, nxt_[last]= -1;
  if(w != -1) prv_[w]= pr;
  csz_[c]= sz, csz_[a]-= sz, head_[c]= c;
 }
};
