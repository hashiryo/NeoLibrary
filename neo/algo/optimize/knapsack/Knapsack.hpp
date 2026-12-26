#pragma once
#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>
// 品物の (価値, 重さ) を全部 add してから build し、solve(cap) で「重さの合計が cap 以下」になる価値の最大値を返す
// ナップサック。半分全列挙 (meet in the middle) で、品物の数を n として前半 floor(n / 2) 個と後半 ceil(n / 2) 個の
// 部分集合の和を、それぞれ重さの昇順 (同じ重さでは価値の降順) に保ちながら、優越される組 (その組より重さが
// 同じか小さく、価値が同じか大きい別の組がある組) を併合のたびに捨てて持つ。solve は前半の和ごとに、後半で
// 重さが入る最大の価値を、整列した列を後ろから指すポインタを戻しつつ引く。
// build は O(2^(n/2)) (品物 1 つごとの併合で触る組の数の合計)、solve は O(2^(n/2))。前半の表、後半の表、作業用の列に
// (重さ, 価値) を 2^(n/2) 個ずつ 3 本持つので、n = 40 で 48 MB ほど。n がこれより大きいとメモリが足りない。
// 今の Library の optimization/Knapsack.hpp と同じ口 (add(v, w)、build()、solve(cap)) で、同じ答えを返す。
template <class Value, class Weight> class Knapsack {
 using wv= std::pair<Weight, Value>;
 std::vector<wv> items_, left_, right_, tmp_;
 // items_[b, e) の部分集合の和のうち、優越される組を捨てたものを、重さの昇順に table に入れる。
 void build_half(int b, int e, std::vector<wv>& table) {
  const std::size_t full= std::size_t(1) << (e - b);
  table.clear(), table.reserve(full), table.emplace_back();
  tmp_.clear(), tmp_.reserve(full);
  for(int i= b; i < e; ++i) {
   const auto [w, v]= items_[i];
   const std::size_t size= table.size();
   table.resize(2 * size);
   for(std::size_t s= 0; s < size; ++s) table[size + s]= wv(table[s].first + w, table[s].second + v);
   tmp_.resize(2 * size);
   std::size_t a= 0, c= size, k= 0;
   bool has= false;
   Value best{};
   while(a < size || c < 2 * size) {
    const bool take_a= c == 2 * size || (a < size && (table[a].first < table[c].first || (table[a].first == table[c].first && table[c].second < table[a].second)));
    const wv& cand= take_a ? table[a] : table[c];
    ++(take_a ? a : c);
    if(has && cand.second <= best) continue;
    has= true, best= cand.second, tmp_[k++]= cand;
   }
   tmp_.resize(k), table.swap(tmp_);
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
