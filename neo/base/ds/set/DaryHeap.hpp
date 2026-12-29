#pragma once
#include <cassert>
#include <utility>
#include <vector>
// 添字つきの d 分ヒープ (decrease-key あり)。鍵は比べられる型なら何でもよく、頂点は 0 以上 n 未満の int。
// push_or_decrease(v, key) は、v がすでにヒープにあれば鍵を下げて sift up し、無ければ積む。鍵は今より下げるときだけ渡す。
// pop() は最小の (鍵, 頂点) を返す。pos_[v] がヒープの位置を持つので、同じ頂点は 1 つしか入らない (遅延削除をしない)。
// D は子の数で、既定は 4 (procon-judge の yosupo-shortest-path の書き比べで 2 より速かった)。
// 今の Library の Dijkstra の部品と違い、鍵の型を固定しない。
template <class Key, int D= 4> class DaryHeap {
 static_assert(D >= 2, "DaryHeap の D は 2 以上");
 public:
  explicit DaryHeap(int n= 0): pos_(n, -1) {}
  [[gnu::always_inline]] bool empty() const { return size_ == 0; }
  [[gnu::always_inline]] int size() const { return size_; }
  [[gnu::always_inline]] void push_or_decrease(int v, Key key) {
   int i= pos_[v];
   if(i >= 0) {
    assert(!(key_[i] < key));  // 上げる向きの書き換えはヒープを壊すので、下げるときだけ呼ぶ
    key_[i]= key;
   } else {
    i= size_++;
    if((int)key_.size() <= i) key_.push_back(key), val_.push_back(v);
    else key_[i]= key, val_[i]= v;
    pos_[v]= i;
   }
   sift_up(i);
  }
  std::pair<Key, int> pop() {
   const Key key= key_[0];
   const int v= val_[0];
   pos_[v]= -1;
   if(--size_ > 0) {
    const Key last_key= key_[size_];
    const int last_val= val_[size_];
    key_[0]= last_key, val_[0]= last_val;
    sift_down(0);
   }
   return {key, v};
  }
 private:
  static constexpr int parent_of(int i) { return (i - 1) / D; }
  // i の鍵を下げたとき、親と比べて上がっていく。
  void sift_up(int i) {
   const Key key= key_[i];
   const int v= val_[i];
   while(i > 0) {
    const int p= parent_of(i);
    if(!(key < key_[p])) break;
    key_[i]= key_[p], val_[i]= val_[p], pos_[val_[i]]= i;
    i= p;
   }
   key_[i]= key, val_[i]= v, pos_[v]= i;
  }
  // 根を最後の要素で置き換えたとき、子のうち最小のものと比べて下がっていく。
  void sift_down(int i) {
   const Key key= key_[i];
   const int v= val_[i];
   for(;;) {
    const int first= D * i + 1;
    if(first >= size_) break;
    int best= first;
    const int end= first + D < size_ ? first + D : size_;
    for(int j= first + 1; j < end; ++j)
     if(key_[j] < key_[best]) best= j;
    if(!(key_[best] < key)) break;
    key_[i]= key_[best], val_[i]= val_[best], pos_[val_[i]]= i;
    i= best;
   }
   key_[i]= key, val_[i]= v, pos_[v]= i;
  }
  std::vector<Key> key_;
  std::vector<int> val_, pos_;
  int size_= 0;
};
