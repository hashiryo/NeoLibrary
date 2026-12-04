#pragma once
#include <algorithm>
#include <cstddef>
#include <vector>
// 分割マトロイド。要素 x は組 part[x] に属し (-1 なら制限なし)、組 c からは cap[c] 個まで選べる。閉路は、x と同じ組で
// I に入っている要素の全部。
class PartitionMatroid {
 std::vector<int> part_, cap_, cnt_, start_, mem_;
public:
 PartitionMatroid(const std::vector<int>& part, const std::vector<int>& cap): part_(part), cap_(cap), cnt_(cap.size()), start_(cap.size() + 1) {}
 int size() const { return part_.size(); }
 void build(const std::vector<int>& I) {
  std::fill(cnt_.begin(), cnt_.end(), 0);
  for(int y: I)
   if(part_[y] >= 0) ++cnt_[part_[y]];
  for(size_t c= 0; c < cnt_.size(); ++c) start_[c + 1]= start_[c] + cnt_[c];
  mem_.resize(start_.back());
  for(int y: I)
   if(part_[y] >= 0) mem_[start_[part_[y] + 1] - cnt_[part_[y]]--]= y;
  for(size_t c= 0; c < cnt_.size(); ++c) cnt_[c]= start_[c + 1] - start_[c];
 }
 [[gnu::always_inline]] bool can_add(int x) const { return part_[x] < 0 || cnt_[part_[x]] < cap_[part_[x]]; }
 void add(int x) {
  if(part_[x] >= 0) ++cnt_[part_[x]];
 }
 [[gnu::always_inline]] bool can_exchange(int y, int x) const { return can_add(x) || part_[y] == part_[x]; }
 template <class F> void circuit(int x, F&& f) const {
  for(int k= start_[part_[x]]; k < start_[part_[x] + 1]; ++k) f(mem_[k]);
 }
};
