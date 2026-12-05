#pragma once
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 長さ優先の分解 (long-path decomposition)。骨格 Tree を受け、各頂点の高さ、長い子 (高さが最大の子)、道の頭、
// 深さで添字を付ける DP の配列を道ごとに共有するための位置を出す。長い子の位置は親の位置 + 1 になるので、
// 道の上の DP の値は 1 本の配列の連続した区間に並び、長い子でない子の値を親の段へ 1 つずらして併合できる。
//   LongPathDecomposition lp(t);  // 骨格から (森でもよい)。t は lp より長く生きていること
// lp.height(v)        v の部分木の高さ (v から下への最長の辺の数)
// lp.long_child(v)    高さが最大の子 (子が無ければ -1)。同じ高さの子が複数あるときは位置の小さい方
// lp.head(v)          v を含む道の頭 (道の上で一番上の頂点)
// lp.index(v)         共有配列での v の位置。長い子は index(v) + 1
// lp.chain_length(h)  道 h の長さ (height(h) + 1)。道の区間は [index(h), index(h) + chain_length(h))
// lp.array_size()     共有配列の大きさ (n)
// lp.merge_children(v, f)  v の長い子でない子 c について f(dst, src, len) を呼ぶ。dst = index(v) + 1、
//                     src = index(c)、len = height(c) + 1。dst 側の区間は、道の終わりまでに収まる。
// 使い方 (深さで添字を付ける DP を 1 本の配列で回す)。答えは、併合で値を足すたびに (数, 深さ) の最大を直して出す。
//   Tree t(n, es);
//   LongPathDecomposition lp(t);
//   std::vector<int> dp(lp.array_size()), ans(n);
//   for(int i= n; i-- > 0;) {
//    const int v= t.to_vertex(i), base= lp.index(v), lc= lp.long_child(v);
//    dp[base]= 1;
//    int best= lc >= 0 ? ans[lc] + 1 : 0;
//    lp.merge_children(v, [&](int dst, int src, int len) {
//     for(int j= 0; j < len; ++j) {
//      dp[dst + j]+= dp[src + j];
//      const int d= dst + j - base;
//      if(dp[base + d] > dp[base + best] || (dp[base + d] == dp[base + best] && d < best)) best= d;
//     }
//    });
//    if(dp[base + best] == 1) best= 0;
//    ans[v]= best;
//   }
// 骨格の位置の逆順は、子が親より先に来る順。共有配列は 0 で埋めなくてよい。どの要素も、その頂点を回すときに
// 1 で書いてから、長い子でない子の併合で足される。
// 再帰しない。計算量は O(N)、作業領域は頂点あたり 4 個の int。
namespace long_path_decomposition_internal {
template <class T, std::size_t OFF> using Vec= std::vector<T, alloc_internal::AllocNoInit<T, OFF>>;
}  // namespace long_path_decomposition_internal
class LongPathDecomposition {
 long_path_decomposition_internal::Vec<int, 0> height_;
 long_path_decomposition_internal::Vec<int, 64> long_child_;
 long_path_decomposition_internal::Vec<int, 128> head_;
 long_path_decomposition_internal::Vec<int, 192> index_;
 const Tree* t_= nullptr;
 int n_= 0;
public:
 LongPathDecomposition()= default;
 explicit LongPathDecomposition(const Tree& t) { build(t); }
 void build(const Tree& t) {
  t_= &t, n_= int(t.size());
  height_.assign(std::size_t(n_), 0);
  long_child_.assign(std::size_t(n_), -1);
  head_.assign(std::size_t(n_), -1);
  index_.resize(std::size_t(n_));
  if(n_ <= 0) return;
  // 高さと長い子。位置の逆順は子が親より先に来る順。同じ高さなら位置の小さい方を残す。
  for(int i= n_; i--;) {
   const int v= t.to_vertex(i), p= t.parent(v);
   if(p < 0) continue;
   const int h= height_[v] + 1;
   if(h >= height_[p]) height_[p]= h, long_child_[p]= v;
  }
  // 道ごとに、共有配列の区間を配る。道の頭は根か、長い子でない子。道を頭から長い子へ 1 回たどると
  // 頂点の数がそのまま道の長さ (height(h) + 1) になる。
  int cur= 0;
  for(int i= 0; i < n_; ++i) {
   const int v= t.to_vertex(i), p= t.parent(v);
   if(p >= 0 && long_child_[p] == v) continue;
   for(int x= v, k= cur; x >= 0; x= long_child_[x], ++k) head_[x]= v, index_[x]= k;
   cur+= height_[v] + 1;
  }
  assert(cur == n_);
 }
 [[gnu::always_inline]] int height(int v) const { return height_[v]; }
 [[gnu::always_inline]] int long_child(int v) const { return long_child_[v]; }
 [[gnu::always_inline]] int head(int v) const { return head_[v]; }
 [[gnu::always_inline]] int index(int v) const { return index_[v]; }
 // 道 h の長さ。道の区間は [index(h), index(h) + chain_length(h))。
 [[gnu::always_inline]] int chain_length(int h) const { return height_[h] + 1; }
 [[gnu::always_inline]] int size() const { return n_; }
 [[gnu::always_inline]] int array_size() const { return n_; }
 // v の長い子でない子 c について、f(dst, src, len) を呼ぶ。子は位置の順。dst = index(v) + 1、src = index(c)。
 // len は c の段の数 (height(c) + 1)。長い子の値は既に index(v) + 1 から並んでいるので、呼ばない。
 template <class F> void merge_children(int v, const F& f) const {
  assert(t_);
  const int lc= long_child_[v], dst= index_[v] + 1;
  for(const int c: t_->children(v))
   if(c != lc) f(dst, index_[c], height_[c] + 1);
 }
};
