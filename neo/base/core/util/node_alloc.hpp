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
 static inline Slot *free_= nullptr, *cur_= nullptr, *end_= nullptr;
 static inline std::size_t chunk_= 32;  // 次にまとめて確保する節の数
public:
 using value_type= T;
 NodeAlloc()= default;
 template <class U> NodeAlloc(const NodeAlloc<U>&) {}
 T* allocate(std::size_t n) {
  if(n != 1) return std::allocator<T>().allocate(n);
  if(Slot* const p= free_) return free_= p->next, reinterpret_cast<T*>(p);
  if(cur_ == end_) cur_= std::allocator<Slot>().allocate(chunk_), end_= cur_ + chunk_, chunk_= std::min(chunk_ * 2, std::size_t(1) << 14);
  return reinterpret_cast<T*>(cur_++);
 }
 void deallocate(T* p, std::size_t n) {
  if(n != 1) return std::allocator<T>().deallocate(p, n);
  Slot* const s= reinterpret_cast<Slot*>(p);
  s->next= free_, free_= s;
 }
 template <class U> bool operator==(const NodeAlloc<U>&) const { return true; }
};
