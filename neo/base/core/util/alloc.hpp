#pragma once
#include <cstddef>
#include <new>
#include <utility>
#ifdef __linux__
#include <sys/mman.h>
#endif
// 1 MB 以上の確保は 2 MB 境界に寄せ、Linux では huge page を頼む。1 MB 未満は 64 byte 境界にする。
// OFF は配列の先頭をずらす byte 数で、2 本の配列を同じ 2 MB 境界から始めないために使う。
namespace alloc_internal {
template <class T, std::size_t OFF= 0>
struct Alloc {
 using value_type= T;
 template <class U> struct rebind {
  using other= Alloc<U, OFF>;
 };
 Alloc()= default;
 template <class U> Alloc(const Alloc<U, OFF>&) {}
 T* allocate(std::size_t n) {
  const std::size_t want= n * sizeof(T) + OFF;
  if(want < (std::size_t(1) << 20)) return reinterpret_cast<T*>(static_cast<char*>(::operator new(want, std::align_val_t(64))) + OFF);
  const std::size_t H= std::size_t(1) << 21, bytes= (want + H - 1) & ~(H - 1);
  char* p= static_cast<char*>(::operator new(bytes, std::align_val_t(H)));
#ifdef __linux__
  madvise(p, bytes, MADV_HUGEPAGE);
#endif
  return reinterpret_cast<T*>(p + OFF);
 }
 void deallocate(T* p, std::size_t n) {
  const std::size_t want= n * sizeof(T) + OFF;
  char* q= reinterpret_cast<char*>(p) - OFF;
  if(want < (std::size_t(1) << 20)) ::operator delete(q, std::align_val_t(64));
  else ::operator delete(q, std::align_val_t(std::size_t(1) << 21));
 }
 template <class U> bool operator==(const Alloc<U, OFF>&) const { return true; }
};
// vector の resize で新しい要素を 0 で埋めない確保 (どの要素も使う前に必ず書く配列用)。
template <class T, std::size_t OFF= 0>
struct AllocNoInit: Alloc<T, OFF> {
 using value_type= T;
 template <class U> struct rebind {
  using other= AllocNoInit<U, OFF>;
 };
 AllocNoInit()= default;
 template <class U> AllocNoInit(const AllocNoInit<U>&) {}
 template <class U> void construct(U* p) noexcept { ::new(static_cast<void*>(p)) U; }
 template <class U, class... A> void construct(U* p, A&&... a) { ::new(static_cast<void*>(p)) U(std::forward<A>(a)...); }
 template <class U> bool operator==(const AllocNoInit<U, OFF>&) const { return true; }
};
}  // namespace alloc_internal
