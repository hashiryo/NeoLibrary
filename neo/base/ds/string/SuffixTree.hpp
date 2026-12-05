#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <span>
#include <string>
#include <utility>
#include <vector>
#include "neo/base/ds/string/suffix_array.hpp"
#include "neo/base/ds/tree/CartesianTree.hpp"
#include "neo/base/ds/tree/HeavyLightDecomposition.hpp"
// 接尾辞木。文字列の接尾辞を葉に持つ木を、接尾辞配列と LCP 配列から作る。同じ接尾辞の集合を持つ部分文字列を 1 つの節にまとめた形
// (縮めた木) で、節 i は接尾辞配列の区間 [l, r) と深さの範囲 (h, hh] を持つ。長さが h より長く hh 以下の部分文字列が、区間 [l, r) の
// 接尾辞に共通して現れ、節の部分木の葉がその区間の接尾辞になる。h は親の節の hh である。
//   SuffixTree st(s);         // 文字列から (接尾辞配列と LCP 配列を作る)
//   SuffixTree st(sa, lcp);   // 接尾辞配列と LCP 配列から (lcp[i] は sa[i] と sa[i + 1] の接尾辞の LCP、長さ n - 1)
//   st.size(): 節の数。節 0 は根で、区間 [0, n)、深さ (0, 0]
//   st[i]: (l, r, h, hh)
//   st.edges: 木の辺の並び (EdgeRange。親から子へ)
//   st.tree: 辺から作った HL 分解 (節の番号がそのまま頂点の番号)
//   st.occurrences(v): r - l (部分文字列の出現回数)
//   st.sa_range(v): 接尾辞配列の区間 [l, r)
//   st.depth_range(v): 深さの範囲 (h, hh]
//   st.parent(v): 親の節 (根は -1)
//   st.children(v): 辞書順の子の列 (子の先頭の文字の順。初めて呼んだときに組む)
//   st.substr(l): 接尾辞 s[l, n) の葉の節
//   st.substr(l, n): 部分文字列 s[l, l + n) に当たる節 (h < n <= hh の節。n は接尾辞の長さ以下)
// 節の番号は、辞書順の深さ優先の行きがけ順 (接尾辞配列の区間の左端の順、左の子が先) に振る。番号の順に回ると、異なる
// 部分文字列が辞書順に出る。骨格 tree の位置は重い子が先の行きがけ順なので、節の番号とは別の並びになる。
// 作り方は今の Library の string/SuffixTree.hpp と同じで、LCP 配列の最小の Cartesian 木を深さ優先でたどり、節を左の子から順に作る
// (LCP 配列の区間が接尾辞配列の区間に当たる)。たどる順は作業の配列に積んで回す (深い木でも呼び出しの段が増えない)。
struct SuffixTree {
 std::vector<std::array<int, 2>> edges;  // 木の辺 (親, 子)。根は 0
 HeavyLightDecomposition tree;           // 辺から作った HL 分解
 std::vector<std::array<int, 4>> node;    // 節 i: (接尾辞配列の区間 l, r, 深さの範囲 h, hh)
 std::vector<int> suf;                   // 接尾辞 s[l, n) の葉の節
 // 辞書順の子の CSR (cc が size() + 1 個、cs が size() 個)。初めて children を呼んだときに組む。空ならまだ組んでいない。
 mutable std::vector<int> cbuf;
 SuffixTree()= default;
 explicit SuffixTree(const std::string& s) {
  const std::vector<int> sa= suffix_array(s);
  build(sa, lcp_array(s, sa));
 }
 SuffixTree(const std::vector<int>& sa, const std::vector<int>& lcp) { build(sa, lcp); }
 int size() const { return int(node.size()); }
 [[gnu::always_inline]] const std::array<int, 4>& operator[](int i) const { return node[i]; }
 auto begin() const { return node.begin(); }
 auto end() const { return node.end(); }
 [[gnu::always_inline]] int occurrences(int v) const { return node[v][1] - node[v][0]; }
 [[gnu::always_inline]] std::pair<int, int> sa_range(int v) const { return {node[v][0], node[v][1]}; }
 [[gnu::always_inline]] std::pair<int, int> depth_range(int v) const { return {node[v][2], node[v][3]}; }
 [[gnu::always_inline]] int parent(int v) const { return tree.parent(v); }
 std::span<const int> children(int v) const {
  build_children();
  if(node.empty()) return {};
  const int m= int(node.size());
  return {cbuf.data() + (m + 1 + cbuf[v]), std::size_t(cbuf[v + 1] - cbuf[v])};
 }
 [[gnu::always_inline]] int substr(int l) const { return suf[l]; }
 // 部分文字列 s[l, l + n) に当たる節。葉から、親の深さが n 未満になるまで鎖を上がり、その鎖の中で深さが初めて n 以上になる節を二分探索で選ぶ。
 int substr(int l, int n) const {
  for(int v= suf[l], u, w;; v= w)
   if(u= tree.head(v), w= tree.parent(u); w == -1 || node[w][3] < n) {
    int ok= tree.to_seq(v), ng= tree.to_seq(u) - 1;
    for(int m; ok - ng > 1;) {
     m= (ok + ng) / 2;
     if(n <= node[tree.to_vertex(m)][3]) ok= m;
     else ng= m;
    }
    return tree.to_vertex(ok);
   }
 }
private:
 // 辞書順の子の列を組む。節の番号が辞書順の行きがけ順なので、番号の小さい順に親へ配れば、子が先頭の文字の順に並ぶ。
 void build_children() const {
  if(!cbuf.empty() || node.empty()) return;
  const int m= int(node.size());
  cbuf.assign(2 * std::size_t(m) + 1, 0);
  int* cc= cbuf.data(), *cs= cc + m + 1;
  for(int v= 0; v < m; ++v) {
   const int p= tree.parent(v);
   if(p >= 0) ++cc[p + 1];
  }
  for(int v= 0; v < m; ++v) cc[v + 1]+= cc[v];
  for(int v= 0; v < m; ++v) {
   const int p= tree.parent(v);
   if(p >= 0) cs[cc[p]++]= v;
  }
  for(int v= m; v--;) cc[v + 1]= cc[v];
  cc[0]= 0;
 }
 void build(const std::vector<int>& sa, const std::vector<int>& lcp) {
  const int n= int(sa.size());
  assert(n <= 1 || int(lcp.size()) == n - 1);
  node.clear(), edges.clear(), suf.assign(n, 0), cbuf.clear();
  node.push_back({0, n, 0, 0});
  if(n <= 1) {
   if(n == 1) edges.push_back({0, 1}), node.push_back({0, 1, 0, 1}), suf[0]= 1;
   tree= HeavyLightDecomposition(int(node.size()), edges, 0);
   return;
  }
  const CartesianTree ct(lcp);
  struct Task {
   int p, idx, h;
   bool leaf;  // 真なら接尾辞 sa[idx] の葉を作る
  };
  std::vector<Task> stk;
  if(const int r= ct.root(); lcp[r] > 0)  // すべての接尾辞に共通する接頭辞があれば、根の下に節を 1 つ置く
   edges.push_back({0, 1}), node.push_back({0, n, 0, lcp[r]}), stk.push_back({1, r, lcp[r], false});
  else stk.push_back({0, r, 0, false});
  while(!stk.empty()) {
   const Task t= stk.back();
   stk.pop_back();
   if(t.leaf) {
    const int len= n - sa[t.idx];
    if(t.h < len) edges.push_back({t.p, int(node.size())}), suf[sa[t.idx]]= int(node.size()), node.push_back({t.idx, t.idx + 1, t.h, len});
    else suf[sa[t.idx]]= t.p;  // 接尾辞が節の深さで終わるので、葉は親の節そのもの
    continue;
   }
   const auto [l, r0]= ct.range(t.idx);
   const int hh= lcp[t.idx];
   int p= t.p;
   if(t.h < hh) edges.push_back({p, int(node.size())}), p= int(node.size()), node.push_back({l, r0 + 1, t.h, hh});
   const auto [lch, rch]= ct.children(t.idx);
   if(rch == -1) stk.push_back({p, t.idx + 1, hh, true});  // 節の番号を今の Library と同じにするため、右の子の側を先に積む
   else stk.push_back({p, rch, hh, false});
   if(lch == -1) stk.push_back({p, t.idx, hh, true});
   else stk.push_back({p, lch, hh, false});
  }
  tree= HeavyLightDecomposition(int(node.size()), edges, 0);
 }
};
