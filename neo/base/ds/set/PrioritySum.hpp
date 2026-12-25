#pragma once
#include <cassert>
#include <cstddef>
#include <functional>
#include <queue>
#include <type_traits>
#include <vector>
// 多重集合に値を足し、消しながら、Max = true なら大きいほうから k 個の和と k 番目の値を O(log n) で答える。
// Max = false なら小さいほうから k 個を対象にする。k は set_k で変えられる。
//   PrioritySum<T, Max> ps(k): k 個 (k は 0 以上) を対象にして始める。
//   insert(x): x を 1 つ足す。erase(x): x を 1 つ消す (x が入っていること)。
//   sum():   対象の最大 k 個と最小側の和。要素が k 個より少なければ全部の和。
//   kth():   対象の k 番目の値 (1 <= k <= size() のとき)。
//   set_k(k): 対象の個数を変える。size(): 要素の数。k(): 今の k。
// 値は T の中で順序と和と差が定義されていること。同じ値が重なってもよい。
// 上位 k 個を hi (Max のときは最小ヒープ、top が k 番目)、残りを lo (最大ヒープ) に持ち、消した値は別のヒープに
// 積んで先頭に来たときに読み飛ばす。hi の top が k 番目になるので kth() は O(1)。
namespace priority_sum_internal {
template <class T, bool Max> struct HeapTypes {
 using HiCmp= std::conditional_t<Max, std::greater<T>, std::less<T>>;
 using LoCmp= std::conditional_t<Max, std::less<T>, std::greater<T>>;
 using HiHeap= std::priority_queue<T, std::vector<T>, HiCmp>;
 using LoHeap= std::priority_queue<T, std::vector<T>, LoCmp>;
};
}  // namespace priority_sum_internal
template <class T, bool Max = true> class PrioritySum {
 using HiCmp= typename priority_sum_internal::HeapTypes<T, Max>::HiCmp;
 using HiHeap= typename priority_sum_internal::HeapTypes<T, Max>::HiHeap;
 using LoHeap= typename priority_sum_internal::HeapTypes<T, Max>::LoHeap;
 HiHeap hi_, del_hi_;
 LoHeap lo_, del_lo_;
 T sum_{};
 int k_= 0;
 void clean_hi() {
  while(!hi_.empty() && !del_hi_.empty() && hi_.top() == del_hi_.top()) hi_.pop(), del_hi_.pop();
 }
 void clean_lo() {
  while(!lo_.empty() && !del_lo_.empty() && lo_.top() == del_lo_.top()) lo_.pop(), del_lo_.pop();
 }
 void fix() {
  clean_hi(), clean_lo();
  while(int(hi_.size()) - int(del_hi_.size()) < k_ && !lo_.empty()) {
   const T x= lo_.top();
   lo_.pop();
   if(!del_lo_.empty() && x == del_lo_.top()) {
    del_lo_.pop();
    continue;
   }
   sum_+= x, hi_.push(x);
  }
  while(int(hi_.size()) - int(del_hi_.size()) > k_) {
   clean_hi();
   const T x= hi_.top();
   hi_.pop();
   if(!del_hi_.empty() && x == del_hi_.top()) {
    del_hi_.pop();
    continue;
   }
   sum_-= x, lo_.push(x);
  }
  clean_hi(), clean_lo();
 }
public:
 explicit PrioritySum(int k= 0): k_(k) { assert(k >= 0); }
 void insert(const T& x) {
  hi_.push(x), sum_+= x;
  fix();
 }
 void erase(const T& x) {
  clean_hi(), clean_lo();
  if(!hi_.empty() && x == hi_.top()) sum_-= x, hi_.pop();
  else if(!hi_.empty() && HiCmp{}(x, hi_.top())) sum_-= x, del_hi_.push(x);
  else del_lo_.push(x);
  fix();
 }
 T sum() const { return sum_; }
 T kth() {
  assert(0 < k_ && k_ <= size());
  clean_hi();
  return hi_.top();
 }
 void set_k(int k) {
  assert(k >= 0);
  k_= k;
  fix();
 }
 int k() const { return k_; }
 int size() const { return int(hi_.size()) + int(lo_.size()) - int(del_hi_.size()) - int(del_lo_.size()); }
};
