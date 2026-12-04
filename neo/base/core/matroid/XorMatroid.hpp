#pragma once
#include <algorithm>
#include <vector>
// GF(2) の線形マトロイド (64 bit のベクトル)。build で I の基底を掃き出し、各行が I のどの要素の xor かを 64 bit の印で
// 持つ (|I| <= 64)。x を基底で消して 0 になれば従属で、残った印が閉路。消した結果は覚えておき、基底が変わるまで使い回す。
// add は行を足すだけなので、従属だった要素の結果はそのまま使え、独立だった要素の結果だけが古くなる (add の回数の印を
// 別に付けて見分ける)。build は I が今の並びと同じなら何もしない (add した順の I を渡されたときがこれ)。
class XorMatroid {
 std::vector<unsigned long long> v_, memo_;
 std::vector<int> idx_, elem_;
 std::vector<unsigned> stamp_, astamp_;
 unsigned long long row_[64]= {}, mask_[64]= {};
 unsigned now_= 1, adds_= 0;
 // x を消したあとの印。独立なら ~0
 unsigned long long reduce(int x) {
  if(stamp_[x] == now_ && (memo_[x] != ~0ULL || astamp_[x] == adds_)) return memo_[x];
  stamp_[x]= now_;
  unsigned long long a= v_[x], m= 0;
  while(a) {
   const int b= 63 - __builtin_clzll(a);
   if(!row_[b]) return astamp_[x]= adds_, memo_[x]= ~0ULL;
   a^= row_[b], m^= mask_[b];
  }
  return memo_[x]= m;
 }
 void insert(int x) {
  const int k= elem_.size();
  elem_.push_back(x), idx_[x]= k;
  unsigned long long a= v_[x], m= 1ULL << k;
  while(a) {
   const int b= 63 - __builtin_clzll(a);
   if(!row_[b]) {
    row_[b]= a, mask_[b]= m;
    break;
   }
   a^= row_[b], m^= mask_[b];
  }
 }
public:
 explicit XorMatroid(const std::vector<unsigned long long>& v): v_(v), memo_(v.size()), idx_(v.size(), -1), stamp_(v.size(), 0), astamp_(v.size(), 0) {}
 int size() const { return v_.size(); }
 void build(const std::vector<int>& I) {
  if(I == elem_) return;
  for(int y: elem_) idx_[y]= -1;
  elem_.clear();
  std::fill(row_, row_ + 64, 0);
  for(int y: I) insert(y);
  ++now_;
 }
 bool can_add(int x) { return reduce(x) == ~0ULL; }
 void add(int x) { insert(x), ++adds_; }
 bool can_exchange(int y, int x) {
  const unsigned long long m= reduce(x);
  return m == ~0ULL || (m >> idx_[y] & 1);
 }
 template <class F> void circuit(int x, F&& f) {
  for(unsigned long long m= reduce(x); m; m&= m - 1) f(elem_[__builtin_ctzll(m)]);
 }
};
