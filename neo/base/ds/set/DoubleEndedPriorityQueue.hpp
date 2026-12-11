#pragma once
#include <utility>
#include <vector>
// 両端から取り出せる優先度付きキュー (間隔ヒープ)。
// 各節点が最小側と最大側の 1 つずつ (最後の節点だけ 1 つ) の値を持つ。
// 節点 k の最小側は部分木の最小、最大側は部分木の最大になっている。
// 値は a[2k] (最小側) と a[2k + 1] (最大側) に置く。
// 最小側の列も最大側の列も二分ヒープで、同じ節点の 2 つの値は最小側 <= 最大側を満たす。
// 比較は T の < だけで書く。同じ値をいくつ入れてもよい。
template <class T> class DoubleEndedPriorityQueue {
 public:
  [[gnu::always_inline]] bool empty() const { return a_.empty(); }
  [[gnu::always_inline]] int size() const { return int(a_.size()); }
  [[gnu::always_inline]] const T& min() const { return a_[0]; }
  [[gnu::always_inline]] const T& max() const { return a_.size() == 1 || !(a_[0] < a_[1]) ? a_[0] : a_[1]; }
  // x を入れる。O(log n)。
  void push(const T& x) {
   const int n= int(a_.size());
   if(n == 0) {
    a_.push_back(x);
    return;
   }
   if(n & 1) {
    // 最後の節点が最小側だけを持つ。x を入れて 2 つの値にする。
    const int k= n / 2;
    if(a_[2 * k] < x) {
     a_.push_back(x);
    } else {
     const T y= a_[2 * k];
     a_[2 * k]= x;
     a_.push_back(y);
    }
    sift_up_pair(k);
   } else {
    // 最後の節点を新しく作り、最小側だけに x を置いて上へ運ぶ。
    a_.push_back(x);
    sift_up_single(n / 2);
   }
  }
  // 最小の値を 1 つ取り除いて返す。O(log n)。空のときは呼ばない。
  T pop_min() {
   T ret= std::move(a_[0]);
   const T y= std::move(a_.back());
   a_.pop_back();
   if(a_.empty()) return ret;
   a_[0]= y;
   sift_down_min(0);
   return ret;
  }
  // 最大の値を 1 つ取り除いて返す。O(log n)。空のときは呼ばない。
  T pop_max() {
   if(a_.size() == 1) {
    T ret= std::move(a_[0]);
    a_.pop_back();
    return ret;
   }
   if(a_.size() == 2) {
    T ret= std::move(a_[1]);
    a_.pop_back();
    return ret;
   }
   T ret= std::move(a_[1]);
   const T y= std::move(a_.back());
   a_.pop_back();
   a_[1]= y;
   sift_down_max(0);
   return ret;
  }

 private:
  std::vector<T> a_;
  // 節点の数。最後の節点は最小側だけを持つことがある。
  [[gnu::always_inline]] int nodes() const { return int((a_.size() + 1) / 2); }
  [[gnu::always_inline]] bool has_hi(int k) const { return 2 * k + 1 < int(a_.size()); }
  // 節点 k が 2 つの値を持つとき、親との間の違反を上へ運ぶ。
  void sift_up_pair(int k) {
   while(k > 0) {
    const int p= (k - 1) / 2;
    if(a_[2 * k] < a_[2 * p]) {
     std::swap(a_[2 * k], a_[2 * p]), k= p;
     continue;
    }
    if(a_[2 * p + 1] < a_[2 * k + 1]) {
     std::swap(a_[2 * k + 1], a_[2 * p + 1]), k= p;
     continue;
    }
    break;
   }
  }
  // 節点 k が 1 つの値 (a[2k]) のとき、親の区間 [a[2p], a[2p + 1]] に収まる所まで上へ運ぶ。
  // 親に収まらない側へ移したあとは、親の 2 つの値として上へ運ぶ。
  void sift_up_single(int k) {
   if(k == 0) return;
   const int p= (k - 1) / 2;
   if(a_[2 * k] < a_[2 * p]) {
    std::swap(a_[2 * k], a_[2 * p]);
    sift_up_pair(p);
   } else if(a_[2 * p + 1] < a_[2 * k]) {
    std::swap(a_[2 * k], a_[2 * p + 1]);
    sift_up_pair(p);
   }
  }
  // 最小側をたどって a[2k] の値を下ろす。
  // 最後の節点で最小側と最大側の順が逆になっていたら入れ替え、その値を上へ運ぶ。
  void sift_down_min(int k) {
   const int n= nodes();
   while(2 * k + 1 < n) {
    int c= 2 * k + 1;
    if(2 * k + 2 < n && a_[2 * (2 * k + 2)] < a_[2 * c]) c= 2 * k + 2;
    if(!(a_[2 * c] < a_[2 * k])) break;
    std::swap(a_[2 * k], a_[2 * c]), k= c;
   }
   if(!has_hi(k)) return;
   if(a_[2 * k + 1] < a_[2 * k]) std::swap(a_[2 * k], a_[2 * k + 1]);
   while(k > 0) {
    const int p= (k - 1) / 2;
    if(!(a_[2 * p + 1] < a_[2 * k + 1])) break;
    std::swap(a_[2 * k + 1], a_[2 * p + 1]), k= p;
   }
  }
  // 最大側をたどって a[2k + 1] の値を下ろす。
  // 最後の節点で最小側と最大側の順が逆になっていたら入れ替え、その値を上へ運ぶ。
  void sift_down_max(int k) {
   const int n= nodes();
   while(2 * k + 1 < n) {
    int c= 2 * k + 1;
    if(2 * k + 2 < n) {
     const bool c2= has_hi(2 * k + 2);
     if(has_hi(c) ? a_[2 * c + 1] < (c2 ? a_[2 * (2 * k + 2) + 1] : a_[2 * (2 * k + 2)]) : a_[2 * c] < (c2 ? a_[2 * (2 * k + 2) + 1] : a_[2 * (2 * k + 2)])) c= 2 * k + 2;
    }
    if(!has_hi(c)) {
     if(a_[2 * k + 1] < a_[2 * c]) std::swap(a_[2 * k + 1], a_[2 * c]);
     return;
    }
    if(!(a_[2 * k + 1] < a_[2 * c + 1])) break;
    std::swap(a_[2 * k + 1], a_[2 * c + 1]), k= c;
   }
   if(a_[2 * k + 1] < a_[2 * k]) std::swap(a_[2 * k], a_[2 * k + 1]);
   while(k > 0) {
    const int p= (k - 1) / 2;
    if(!(a_[2 * k] < a_[2 * p])) break;
    std::swap(a_[2 * k], a_[2 * p]), k= p;
   }
  }
};
