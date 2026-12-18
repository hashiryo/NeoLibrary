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
}  // namespace populate_internal
