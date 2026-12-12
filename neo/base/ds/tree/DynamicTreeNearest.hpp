#pragma once
#include <functional>
#include <queue>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/ds/tree/CentroidTree.hpp"
// 点分木の上で、有効な頂点を切り替えながら、ある頂点から一番近い有効な頂点までの重みつき距離を答える。
//   DynamicTreeNearest<W> dn(ct);  // ct はこの型より長く生きていること
//   dn.set_active(v, true);        // 頂点 v を有効にする (false で無効)
//   dn.nearest(v);                 // 一番近い有効な頂点までの距離。有効な頂点が無ければ -1
// 重心 c ごとに、(c からの距離, 頂点) の最小ヒープを持つ。v から見た答えは、v の祖先 c について
// (c から一番近い有効な頂点までの距離) + dist(v, c) の最小になる。有効にするたびに、その頂点の祖先のヒープへ
// 1 つずつ積む。無効にしてもヒープからは消さず、問いのたびに先頭の無効な頂点を落とす (遅延削除)。距離は木の形で
// 決まるので、同じ頂点が有効に戻ったときは古い項目をそのまま使える。
// 計算量は、有効化と無効化が O(log N)、問いが O(log N) と落とした項目の分 (ならし O(log N))。置き場は、積んだ
// 項目の数 (有効にした回数 × 祖先の数) の 8 byte と、重心ごとのヒープの枠 O(N)。
template <class W = int> class DynamicTreeNearest {
 static_assert(std::is_arithmetic_v<W>, "DynamicTreeNearest の W は数値型 (int など) を渡す");
 const CentroidTree<W>* ct_= nullptr;
 std::vector<char> active_;
 using Heap= std::priority_queue<std::pair<W, int>, std::vector<std::pair<W, int>>, std::greater<std::pair<W, int>>>;
 mutable std::vector<Heap> heap_;  // nearest が先頭の無効な項目を落とすので mutable
public:
 DynamicTreeNearest()= default;
 explicit DynamicTreeNearest(const CentroidTree<W>& ct): ct_(&ct), active_(std::size_t(ct.size()), 0), heap_(std::size_t(ct.size())) {}
 [[gnu::always_inline]] int size() const { return ct_ ? ct_->size() : 0; }
 void set_active(int v, bool b) {
  if ((bool)active_[v] == b) return;
  active_[v]= b;
  if (!b) return;
  int c= v;
  for (int i= 0, d= ct_->depth(v); i < d; ++i, c= ct_->parent(c)) heap_[c].push({ct_->dist(v, i), v});
 }
 // 有効な頂点が無ければ -1。
 long long nearest(int v) const {
  long long res= -1;
  int c= v;
  for (int i= 0, d= ct_->depth(v); i < d; ++i, c= ct_->parent(c)) {
   Heap& h= heap_[c];
   while (!h.empty() && !active_[h.top().second]) h.pop();
   if (h.empty()) continue;
   const long long cand= (long long)h.top().first + (long long)ct_->dist(v, i);
   if (res < 0 || cand < res) res= cand;
  }
  return res;
 }
};
