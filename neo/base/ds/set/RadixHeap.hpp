#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>
// 符号なし整数を鍵とする radix heap。取り出す鍵が前に取り出した鍵より小さくならないこと (Dijkstra の距離など) を前提にする。
// 鍵を、最後に取り出した鍵 last_ との排他的論理和の最上位の bit で桶に分ける。桶 0 は last_ と同じ鍵で、次に取り出される。
// 桶 0 が空になったら、空でない一番下の桶の最小の鍵を last_ にして、その桶の中身を配り直す。
// 桶ごとに最小の鍵と、空でない桶の bit の集合を持つので、小さいほうの桶から ctz で選べる。配り直しのときに最小を
// 探し直さない。
// 添字を持たない push、top、pop、peek、empty、size だけの口。同じ鍵の項目は、入れた順の逆に取り出される。
// 押し直しで古い項目を消さない (遅延削除) ので、取り出す側が鍵を今の距離と比べて読み飛ばす。
// 今の Library の RadixHeap から、浮動小数点数と符号つき整数の encoder を落とした形。
template <class Key, class Value> class RadixHeap {
 static_assert(std::is_unsigned_v<Key> && (sizeof(Key) == 4 || sizeof(Key) == 8),
               "RadixHeap の鍵は 32 bit か 64 bit の符号なし整数");
 public:
  [[gnu::always_inline]] bool empty() const { return size_ == 0; }
  [[gnu::always_inline]] int size() const { return size_; }
  // 鍵は、前に取り出した鍵以上にする。
  [[gnu::always_inline]] void push(Key key, Value value) {
   put(key, value);
   ++size_;
  }
  // 最小の鍵と、そのときに入れた値。空のときは使わない。
  [[gnu::always_inline]] std::pair<Key, Value> top() {
   if(bucket_[0].empty()) pull();
   return {last_, bucket_[0].back().second};
  }
  [[gnu::always_inline]] std::pair<Key, Value> pop() {
   if(bucket_[0].empty()) pull();
   --size_;
   const auto r= bucket_[0].back();
   bucket_[0].pop_back();
   return r;
  }
  // このあと何も push しなければ、次の pop() が返す値。空のときは使わない。
  [[gnu::always_inline]] Value peek() const {
   if(!bucket_[0].empty()) return bucket_[0].back().second;
   const int i= std::countr_zero(occupied_) + 1;
   return bucket_[i][min_idx_[i - 1]].second;
  }
 private:
  static constexpr int NG= std::numeric_limits<Key>::digits + 1;  // 桶の数 (鍵の bit の数 + 1)
  // 桶 i に入れ、桶ごとの最小の鍵 (同じ鍵なら最後に入れたもの) を押さえる。桶 0 は配り直しで選ばれないので持たない。
  [[gnu::always_inline]] void put(Key key, Value value) {
   const int i= std::bit_width(key ^ last_);
   auto& bk= bucket_[i];
   const int n= (int)bk.size();
   bk.push_back({key, value});
   if(i) {
    const Key bit= Key(1) << (i - 1);
    if(!(occupied_ & bit)) occupied_|= bit, min_key_[i - 1]= key, min_idx_[i - 1]= n;
    else if(key <= min_key_[i - 1]) min_key_[i - 1]= key, min_idx_[i - 1]= n;
   }
  }
  // 桶 0 が空のとき、鍵のある一番下の桶 i を選び、その最小の鍵を last_ にして、桶 i の中身を配り直す。
  void pull() {
   const int i= std::countr_zero(occupied_) + 1;
   last_= min_key_[i - 1];
   occupied_&= occupied_ - 1;
   auto& src= bucket_[i];
   for(const auto& e: src) put(e.first, e.second);
   src.clear();
  }
  std::array<std::vector<std::pair<Key, Value>>, NG> bucket_;
  std::array<Key, NG - 1> min_key_{};  // 桶 i + 1 の最小の鍵 (空でない印が occupied_ の bit i)
  std::array<int, NG - 1> min_idx_{};  // その項目の桶の中の位置 (同じ鍵なら最後に入れたもの)
  Key occupied_= 0, last_= 0;
  int size_= 0;
};
