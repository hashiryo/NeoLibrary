#pragma once
#include <cassert>
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>
// 符号なし整数を鍵とする radix heap。取り出す鍵が前に取り出した鍵より小さくならないこと (Dijkstra の距離など) を前提にする。
// 鍵を、最後に取り出した鍵 last_ との排他的論理和の最上位の bit で桶に分ける。桶 0 は last_ と同じ鍵で、次に取り出される。
// 桶 0 が空になったら、空でない一番下の桶の最小の鍵を last_ にして、その桶の中身を配り直す。
// 空でない桶は bit の列でも持ち、探さずに分かるようにする (キューが小さいときの取り出しが、桶の数に比例しない)。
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
   assert(key >= last_);  // 前に取り出した鍵より小さい鍵は、黙って順序が崩れる
   put({key, value});
   ++size_;
  }
  // 最小の鍵と、そのときに入れた値。空のときは使わない。
  [[gnu::always_inline]] std::pair<Key, Value> top() {
   if(bucket_[0].empty()) pull();
   return {last_, bucket_[0].back().second};
  }
  std::pair<Key, Value> pop() {
   if(bucket_[0].empty()) pull();
   --size_;
   const auto r= bucket_[0].back();
   bucket_[0].pop_back();
   return r;
  }
  // このあと何も push しなければ、次の pop() が返す値。空のときは使わない。
  // 桶 0 が空なら、次に選ばれる桶を探して、その最小の鍵の項目 (同じ鍵なら最後に入れたもの) の値を返す。
  [[gnu::always_inline]] Value peek() const {
   if(!bucket_[0].empty()) return bucket_[0].back().second;
   const auto& bk= bucket_[std::countr_zero(mask_) + 1];
   Key mn= bk[0].first;
   Value val= bk[0].second;
   for(size_t k= 1; k < bk.size(); ++k)
    if(bk[k].first <= mn) mn= bk[k].first, val= bk[k].second;
   return val;
  }
 private:
  static constexpr int NG= std::numeric_limits<Key>::digits + 1;  // 桶の数 (鍵の bit の数 + 1)
  // 0 なら 0、そうでなければ最上位の bit の位置 + 1 (1 以上 64 以下)。
  static int bucket_of(Key x) { return std::bit_width(x); }
  // 桶 0 が空のとき、鍵のある一番下の桶 i を選び、その最小の鍵を last_ にして、桶 i の中身を配り直す。
  void pull() {
   const int i= std::countr_zero(mask_) + 1;
   mask_&= mask_ - 1;
   Key mn= bucket_[i][0].first;
   for(const auto& e: bucket_[i]) mn= std::min(mn, e.first);
   last_= mn;
   for(const auto& e: bucket_[i]) put(e);  // どれも i より下の桶に入る
   bucket_[i].clear();
  }
  [[gnu::always_inline]] void put(const std::pair<Key, Value>& e) {
   const int b= bucket_of(e.first ^ last_);
   bucket_[b].push_back(e);
   if(b) mask_|= std::uint64_t(1) << (b - 1);
  }
  std::array<std::vector<std::pair<Key, Value>>, NG> bucket_;
  std::uint64_t mask_= 0;  // bit b - 1 は、桶 b が空でないこと
  Key last_= 0;
  int size_= 0;
};
