#pragma once
#include <algorithm>
#include <cstddef>
#include <type_traits>
#include <vector>
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/ds/tree/CentroidTree.hpp"
// 点分木の上で、頂点の値を書き換えながら、ある頂点から距離 k 以内の頂点の値の和を答える。
//   DynamicTreeDistanceRangeSum<W> dr(ct);  // ct はこの型より長く生きていること
//   dr.set(v, x);        // 頂点 v の値を x にする
//   dr.add(v, x);        // 頂点 v の値に x を足す
//   dr.sum_within(v, k); // v から重みつき距離 k 以内 (dist <= k) の頂点の値の和。k < 0 なら 0
// 重心 c ごとに、c からの距離を整列して重複を落とした列と、その列の上での点加算・前置和の Fenwick 木 F_c を持つ。
// 根でない重心 c には、parent(c) からの距離で同じもの G_c も持つ。v の祖先を根までたどり、
//   ans = F_v.pref(k) + sum_{c: v より上の祖先} (F_c.pref(k - dist(v, c)) - G_b.pref(k - dist(v, c)))
// (b は c の子で v を含むもの)。引く相手を 1 つ下の祖先 b にするのが要点で、親と取り違えると二重に引く。
// 計算量は構築 O(N log^2 N)、更新と問いが O(log^2 N)。置き場は、距離の列と Fenwick 木を合わせて O(N log N) の
// 32 bit と 64 bit と、頂点ごとの各祖先の Fenwick 木の位置 (int を 2 本)。頂点ごとの距離の表は CentroidTree が持つ。
namespace dynamic_tree_distance_range_sum_internal {
template <class T, std::size_t OFF> using Vec= std::vector<T, alloc_internal::AllocNoInit<T, OFF>>;
}  // namespace dynamic_tree_distance_range_sum_internal
template <class W = int> class DynamicTreeDistanceRangeSum {
 static_assert(std::is_arithmetic_v<W>, "DynamicTreeDistanceRangeSum の W は数値型 (int など) を渡す");
 using VecW= dynamic_tree_distance_range_sum_internal::Vec<W, 0>;
 using VecS= dynamic_tree_distance_range_sum_internal::Vec<long long, 0>;
 using VecI= dynamic_tree_distance_range_sum_internal::Vec<int, 0>;
 const CentroidTree<W>* ct_= nullptr;
 VecW fuq_, guq_;        // 重心ごとの、距離を整列して重複を落とした列 (F と G)
 VecS ffw_, gfw_;        // その列の上の Fenwick 木。重心ごとに [base + 1, base + len] を使う
 VecI fpos_, gpos_;      // 頂点ごとに stride_ 個。F と G の Fenwick 木の位置 (1 始まり)
 int stride_= 0;         // fpos_ と gpos_ の 1 頂点あたりの枠 (祖先の数の最大)
 std::vector<int> fub_, ful_, ffb_, gub_, gul_, gfb_;
 std::vector<long long> val_;
 void build(const CentroidTree<W>& ct) {
  ct_= &ct;
  const int n= ct.size();
  val_.assign(std::size_t(n), 0);
  fub_.assign(std::size_t(n), 0), ful_.assign(std::size_t(n), 0), ffb_.assign(std::size_t(n), 0);
  gub_.assign(std::size_t(n), 0), gul_.assign(std::size_t(n), 0), gfb_.assign(std::size_t(n), 0);
  if (n <= 0) {
   fuq_.clear(), guq_.clear(), ffw_.clear(), gfw_.clear(), fpos_.clear(), gpos_.clear();
   stride_= 0;
   return;
  }
  // 重心ごとの成分の頂点の数。
  std::vector<int> fc(std::size_t(n), 0);
  for (int v= 0; v < n; ++v) {
   int c= v;
   for (int i= 0, d= ct.depth(v); i < d; ++i, c= ct.parent(c)) ++fc[c];
  }
  // 距離の入れ物の区間を配る。G は根でない重心だけ。
  std::vector<int> foff(std::size_t(n) + 1, 0), goff(std::size_t(n) + 1, 0);
  for (int c= 0; c < n; ++c) {
   foff[c + 1]= foff[c] + fc[c];
   goff[c + 1]= goff[c] + (ct.parent(c) < 0 ? 0 : fc[c]);
  }
  fuq_.resize(std::size_t(foff[n])), guq_.resize(std::size_t(goff[n]));
  {
   std::vector<int> cf(foff.begin(), foff.end() - 1), cg(goff.begin(), goff.end() - 1);
   for (int v= 0; v < n; ++v) {
    int c= v;
    for (int i= 0, d= ct.depth(v); i < d; ++i, c= ct.parent(c)) {
     fuq_[cf[c]++]= ct.dist(v, i);
     if (i + 1 < d) guq_[cg[c]++]= ct.dist(v, i + 1);
    }
   }
  }
  // 重心ごとに整列して重複を落とし、Fenwick 木の枠を配る。
  long long totf= 0, totg= 0;
  for (int c= 0; c < n; ++c) {
   fub_[c]= foff[c];
   {
    W* b= fuq_.data() + foff[c];
    std::sort(b, b + fc[c]);
    ful_[c]= int(std::unique(b, b + fc[c]) - b);
   }
   ffb_[c]= int(totf), totf+= ful_[c] + 1;
   const int gc= goff[c + 1] - goff[c];
   gub_[c]= goff[c];
   if (gc > 0) {
    W* b= guq_.data() + goff[c];
    std::sort(b, b + gc);
    gul_[c]= int(std::unique(b, b + gc) - b);
   } else
    gul_[c]= 0;
   gfb_[c]= int(totg), totg+= gul_[c] + 1;
  }
  ffw_.assign(std::size_t(totf), 0), gfw_.assign(std::size_t(totg), 0);
  // 各頂点の各祖先について、F と G の Fenwick 木の位置 (1 始まり) を先に求めて持つ。並びは CentroidTree の
  // 距離の表と同じ (手前の祖先が先頭)。更新のたびの二分探索が、配列を見るだけになる。
  int maxd= 0;
  for (int v= 0; v < n; ++v) maxd= std::max(maxd, ct.depth(v));
  stride_= maxd;
  fpos_.assign(std::size_t(n) * std::size_t(stride_), 0);
  gpos_.assign(std::size_t(n) * std::size_t(stride_), 0);
  for (int v= 0; v < n; ++v) {
   const std::size_t base= std::size_t(v) * std::size_t(stride_);
   int c= v;
   for (int i= 0, d= ct.depth(v); i < d; ++i, c= ct.parent(c)) {
    const W* bf= fuq_.data() + fub_[c];
    fpos_[base + i]= int(std::lower_bound(bf, bf + ful_[c], ct.dist(v, i)) - bf) + 1;
    if (i + 1 < d) {
     const W* bg= guq_.data() + gub_[c];
     gpos_[base + i]= int(std::lower_bound(bg, bg + gul_[c], ct.dist(v, i + 1)) - bg) + 1;
    }
   }
  }
 }
 [[gnu::always_inline]] long long f_pref(int c, W k) const {
  const W* b= fuq_.data() + fub_[c];
  const int pos= int(std::upper_bound(b, b + ful_[c], k) - b);
  const long long* fw= ffw_.data() + ffb_[c];
  long long s= 0;
  for (int i= pos; i > 0; i-= i & -i) s+= fw[i];
  return s;
 }
 [[gnu::always_inline]] long long g_pref(int c, W k) const {
  const W* b= guq_.data() + gub_[c];
  const int pos= int(std::upper_bound(b, b + gul_[c], k) - b);
  const long long* fw= gfw_.data() + gfb_[c];
  long long s= 0;
  for (int i= pos; i > 0; i-= i & -i) s+= fw[i];
  return s;
 }
public:
 DynamicTreeDistanceRangeSum()= default;
 explicit DynamicTreeDistanceRangeSum(const CentroidTree<W>& ct) { build(ct); }
 [[gnu::always_inline]] int size() const { return ct_ ? ct_->size() : 0; }
 void add(int v, long long x) {
  val_[v]+= x;
  const std::size_t base= std::size_t(v) * std::size_t(stride_);
  int c= v;
  for (int i= 0, d= ct_->depth(v); i < d; ++i, c= ct_->parent(c)) {
   {
    long long* fw= ffw_.data() + ffb_[c];
    for (int j= fpos_[base + i], len= ful_[c]; j <= len; j+= j & -j) fw[j]+= x;
   }
   if (i + 1 < d) {
    long long* fw= gfw_.data() + gfb_[c];
    for (int j= gpos_[base + i], len= gul_[c]; j <= len; j+= j & -j) fw[j]+= x;
   }
  }
 }
 void set(int v, long long x) {
  add(v, x - val_[v]);
  val_[v]= x;
 }
 [[gnu::always_inline]] long long get(int v) const { return val_[v]; }
 long long sum_within(int v, W k) const {
  long long ans= f_pref(v, k);
  int b= v, c= ct_->parent(v);
  for (int i= 1, d= ct_->depth(v); i < d; ++i, b= c, c= ct_->parent(c)) {
   const W dc= ct_->dist(v, i);
   if (k < dc) continue;
   const W kk= k - dc;
   ans+= f_pref(c, kk) - g_pref(b, kk);
  }
  return ans;
 }
};
