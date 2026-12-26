#pragma once
#include <algorithm>
#include <cstddef>
#include <memory>
#include <new>
// std::map や std::set のように、節を 1 個ずつ確保しては解放する容器に渡す allocator。
//   std::map<int, int, std::less<>, NodeAlloc<std::pair<const int, int>>> mp;
// 状態を持たないので、容器は大きくならず、写しも入れ替えも普通の容器と同じにできる。節は同じ型の容器の全部で共有する。解放した節は
// 次の確保で使い回し、プログラムが終わるまで OS に返さない。いくつものスレッドから使わないこと。
template <class T> class NodeAlloc {
 union Slot {
  Slot* next;
  alignas(T) unsigned char body[sizeof(T)];
 };
 // 節 n 個分の塊。塊は確保した順につなぐ。
 struct Chunk {
  Chunk* next;
  std::size_t n;
  Slot* slots;
 };
 static inline Chunk *first_= nullptr, *now_= nullptr;                  // 最初の塊と、いま使っている塊
 static inline Slot *free_= nullptr, *cur_= nullptr, *end_= nullptr;  // 解放した節の列と、いまの塊のまだ使っていない範囲
 static inline std::size_t live_= 0;                                    // 使われている節の数
 static void next_chunk() {
  Chunk*& c= now_ ? now_->next : first_;
  if(!c) {
   const std::size_t n= now_ ? std::min(now_->n * 2, std::size_t(1) << 14) : 32;
   c= new Chunk{nullptr, n, std::allocator<Slot>().allocate(n)};
  }
  now_= c, cur_= c->slots, end_= cur_ + c->n;
 }
public:
 using value_type= T;
 NodeAlloc()= default;
 template <class U> NodeAlloc(const NodeAlloc<U>&) {}
 T* allocate(std::size_t n) {
  if(n != 1) return std::allocator<T>().allocate(n);
  ++live_;
  if(Slot* const p= free_) return free_= p->next, reinterpret_cast<T*>(p);
  if(cur_ == end_) next_chunk();
  return reinterpret_cast<T*>(cur_++);
 }
 void deallocate(T* p, std::size_t n) {
  if(n != 1) return std::allocator<T>().deallocate(p, n);
  Slot* const s= reinterpret_cast<Slot*>(p);
  s->next= free_, free_= s;
  // 1 つも使われなくなったら、最初の塊の先頭から詰め直す。解放した順のまま使い回すと、続けて作った節が離れた番地に散らばる。
  if(--live_ == 0) free_= cur_= end_= nullptr, now_= nullptr;
 }
 template <class U> bool operator==(const NodeAlloc<U>&) const { return true; }
};
