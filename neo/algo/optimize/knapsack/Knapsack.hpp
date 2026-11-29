#pragma once
#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>
// 品物の (価値, 重さ) を全部 add してから build し、solve(cap) で「重さの合計が cap 以下」になる価値の最大値を返す
// ナップサック。半分全列挙 (meet in the middle) で、品物の数を n として前半 floor(n / 2) 個と後半 ceil(n / 2) 個の
// 部分集合の和を、それぞれ重さで整列して持つ。solve は前半の和ごとに、後半で重さが入る最大の価値を、整列した列を
// 後ろから指すポインタを戻しつつ引く。
// build は O(2^(n/2) log 2^(n/2))、solve は O(2^(n/2))。作業用の列も含めて、1 つの半分あたり (重さ, 価値) を
// 2 本ずつ持つので、n = 40 で 48 MB ほど。n がこれより大きいとメモリが足りない。
// 今の Library の optimization/Knapsack.hpp と同じ口 (add(v, w)、build()、solve(cap)) で、同じ答えを返す。
template <class Value, class Weight> class Knapsack {
 using wv= std::pair<Weight, Value>;
 std::vector<wv> items_, left_, right_, tmp_;
 // items_[b, e) の部分集合の和を全部作り、重さで整列して table に入れる。
 void build_half(int b, int e, std::vector<wv>& table) {
  const std::size_t m= std::size_t(e - b);
  table.resize(std::size_t(1) << m);
  table[0]= wv();
  tmp_.resize(std::size_t(1) << m);
  std::size_t size= 1;
  for(int i= b; i < e; ++i, size<<= 1) {
   const auto [w, v]= items_[i];
   for(std::size_t s= 0; s < size; ++s) table[size + s]= wv(table[s].first + w, table[s].second + v);
   std::merge(table.begin(), table.begin() + size, table.begin() + size, table.begin() + 2 * size, tmp_.begin());
   table.swap(tmp_);
  }
 }
public:
 Knapsack()= default;
 // 品物を 1 つ足す。価値が先、重さが後 (今の Library と同じ)。
 [[gnu::always_inline]] void add(Value v, Weight w) { items_.emplace_back(w, v); }
 // 表を作る。add を全部呼んだあとに 1 回呼ぶ。
 [[gnu::always_inline]] void build() {
  const int n= items_.size();
  build_half(0, n / 2, left_);
  build_half(n / 2, n, right_);
  for(std::size_t i= 1; i < right_.size(); ++i) right_[i].second= std::max(right_[i].second, right_[i - 1].second);
 }
 // 重さの合計が cap 以下になる価値の最大値。build のあとに呼ぶ。
 [[gnu::always_inline]] Value solve(Weight cap) const {
  Value ret= 0;
  std::size_t j= right_.size() - 1;
  for(const auto& [w, v]: left_) {
   if(cap < w) break;
   const Weight rest= cap - w;
   while(right_[j].first > rest) --j;
   ret= std::max(ret, v + right_[j].second);
  }
  return ret;
 }
};
