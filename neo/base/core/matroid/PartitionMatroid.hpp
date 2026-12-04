#pragma once
#include <algorithm>
#include <cstddef>
#include <vector>
// 分割マトロイド。要素 x は組 part[x] に属し (-1 なら制限なし)、組 c からは cap[c] 個まで選べる。閉路は、x と同じ組で
// I に入っている要素の全部。mem_ は組ごとに、その組の要素の全数を入れる区画を最初に確保し、I に入っている分を区画の
// 先頭から詰めて持つ。add は区画の末尾に足し、erase は区画の末尾との入れ替えで外す (どちらも O(1))。
class PartitionMatroid {
 std::vector<int> part_, cap_, cnt_, start_, mem_, pos_;
public:
 PartitionMatroid(const std::vector<int>& part, const std::vector<int>& cap): part_(part), cap_(cap), cnt_(cap.size()), start_(cap.size() + 1), pos_(part.size()) {
  for(int p: part)
   if(p >= 0) ++start_[p + 1];
  for(size_t c= 0; c < cnt_.size(); ++c) start_[c + 1]+= start_[c];
  mem_.resize(start_.back());
 }
 int size() const { return part_.size(); }
 void build(const std::vector<int>& I) {
  std::fill(cnt_.begin(), cnt_.end(), 0);
  for(int y: I) {
   const int p= part_[y];
   if(p >= 0) {
    const int k= start_[p] + cnt_[p]++;
    mem_[k]= y, pos_[y]= k;
   }
  }
 }
 [[gnu::always_inline]] bool can_add(int x) const { return part_[x] < 0 || cnt_[part_[x]] < cap_[part_[x]]; }
 void add(int x) {
  const int p= part_[x];
  if(p < 0) return;
  const int k= start_[p] + cnt_[p]++;
  mem_[k]= x, pos_[x]= k;
 }
 void erase(int x) {
  const int p= part_[x];
  if(p < 0) return;
  const int k= pos_[x], last= start_[p] + (--cnt_[p]);
  if(k != last) mem_[k]= mem_[last], pos_[mem_[k]]= k;
 }
 [[gnu::always_inline]] bool can_exchange(int y, int x) const { return can_add(x) || part_[y] == part_[x]; }
 template <class F> void circuit(int x, F&& f) const {
  const int p= part_[x];
  if(p < 0) return;
  for(int k= start_[p]; k < start_[p] + cnt_[p]; ++k) f(mem_[k]);
 }
};
