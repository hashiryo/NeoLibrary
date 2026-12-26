#pragma once
#include <cstddef>
#include <cstdint>
#ifdef __linux__
#include <sys/mman.h>
#endif
// [p, p + bytes) の中のページを、触る前に MADV_POPULATE_WRITE (Linux 5.14+) でまとめて用意させる。
// 1 ページずつ page fault を起こさずに済む。古い kernel と Linux 以外では何もしない。
// gf2p64_kernel と prime_pi が同じ本文を持っていたので、ここに 1 つ置く。公開の名前ではない。
namespace populate_internal {
inline void populate(const void* p, std::size_t bytes) {
#ifdef __linux__
 const std::uintptr_t a= (reinterpret_cast<std::uintptr_t>(p) + 4095) & ~std::uintptr_t(4095), e= (reinterpret_cast<std::uintptr_t>(p) + bytes) & ~std::uintptr_t(4095);
 if(e > a) madvise(reinterpret_cast<void*>(a), e - a, 23);  // MADV_POPULATE_WRITE
#else
 (void)p, (void)bytes;
#endif
}
// [p, p + bytes) の中の、2 MB 境界で区切った分に huge page を頼む。std::vector の領域のように 2 MB 境界から始まらないものに、触る前に使う。
inline void advise_huge(const void* p, std::size_t bytes) {
#ifdef __linux__
 constexpr std::uintptr_t H= std::uintptr_t(1) << 21;
 const std::uintptr_t a= (reinterpret_cast<std::uintptr_t>(p) + H - 1) & ~(H - 1), e= (reinterpret_cast<std::uintptr_t>(p) + bytes) & ~(H - 1);
 if(e > a) madvise(reinterpret_cast<void*>(a), e - a, MADV_HUGEPAGE);
#else
 (void)p, (void)bytes;
#endif
}
}  // namespace populate_internal
