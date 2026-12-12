#pragma once
#include <cstddef>
#include <type_traits>
#include <vector>
#include "neo/base/ds/tree/CentroidTree.hpp"
// 点分木の上で、頂点の値を書き換えながら、ある頂点から見た「値つきの距離の和」sum_w val(w) * dist(v, w) を答える。
//   DynamicTreeDistanceSum<W> ds(ct);  // ct はこの型より長く生きていること
//   ds.set(v, x);      // 頂点 v の値を x にする
//   ds.add(v, x);      // 頂点 v の値に x を足す
//   ds.sum_distance(v);  // v から見た値つきの距離の和 (long long)
// 重心 c の成分について、S_c = sum val(w)、D_c = sum val(w) dist(c, w) を持つ。v の祖先を根までたどり、
// c より下の側 (v を含む枝) は c の子 b の成分の T_b = sum val(w)、U_b = sum val(w) dist(parent(b), w) で引く。
//   ans = D_v + sum_{c: v より上の祖先} (D_c + S_c dist(v, c) - U_b - T_b dist(v, c))
// 更新は v の祖先すべての S と D、および 1 つ下の祖先 b の T と U を直す。計算量は構築 O(N log N)、
// 更新と問いが O(log N)。置き場は重心ごとに 64 bit を 4 本 (S、D、T、U) と、頂点ごとの値で、O(N) ですむ。
template <class W = int> class DynamicTreeDistanceSum {
 static_assert(std::is_arithmetic_v<W>, "DynamicTreeDistanceSum の W は数値型 (int など) を渡す");
 const CentroidTree<W>* ct_= nullptr;
 std::vector<long long> s_, d_, t_, u_, val_;  // S, D, T, U と頂点ごとの値
public:
 DynamicTreeDistanceSum()= default;
 explicit DynamicTreeDistanceSum(const CentroidTree<W>& ct)
   : ct_(&ct), s_(std::size_t(ct.size()), 0), d_(std::size_t(ct.size()), 0), t_(std::size_t(ct.size()), 0), u_(std::size_t(ct.size()), 0), val_(std::size_t(ct.size()), 0) {}
 [[gnu::always_inline]] int size() const { return ct_ ? ct_->size() : 0; }
 void add(int v, long long x) {
  val_[v]+= x;
  int c= v;
  for (int i= 0, dep= ct_->depth(v); i < dep; ++i, c= ct_->parent(c)) {
   s_[c]+= x, d_[c]+= x * (long long)ct_->dist(v, i);
   if (i + 1 < dep) t_[c]+= x, u_[c]+= x * (long long)ct_->dist(v, i + 1);
  }
 }
 void set(int v, long long x) {
  add(v, x - val_[v]);
  val_[v]= x;
 }
 [[gnu::always_inline]] long long get(int v) const { return val_[v]; }
 long long sum_distance(int v) const {
  long long ans= d_[v];
  int b= v, c= ct_->parent(v);
  for (int i= 1, dep= ct_->depth(v); i < dep; ++i, b= c, c= ct_->parent(c)) {
   const long long dc= (long long)ct_->dist(v, i);
   ans+= d_[c] + s_[c] * dc - u_[b] - t_[b] * dc;
  }
  return ans;
 }
};
