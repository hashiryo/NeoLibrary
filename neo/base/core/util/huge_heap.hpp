#pragma once
// include するだけで、glibc の malloc のヒープを、OS に返さず huge page に載せる設定に変える。glibc 以外では何もしない。
// ふつうの glibc は、128 KB 以上の確保を mmap で取って free で OS に返し、ヒープの端が空いても OS に返す。取り直すたびに、4 KB のページの割り当てと 0 埋めがかかる。
// このヘッダは mmap を使わせず (M_MMAP_MAX = 0)、ヒープの端を返させない (M_TRIM_THRESHOLD = -1)。
// さらにヒープの先を 1 GB ぶん番地だけ取っておき (触るまでメモリは使わない)、2 MB の境界から先に huge page を頼む。
// ページの割り当ての回数と、ばらばらの番地を読むときの TLB の外れが減る。触ったページは 2 MB 単位で数えられるので、メモリの使用量は増える。
#include <cstdlib>
#ifdef __GLIBC__
#include <cstdint>
#include <malloc.h>
#include <sys/mman.h>
#include <unistd.h>
namespace huge_heap_internal {
inline bool init() {
 mallopt(M_MMAP_MAX, 0), mallopt(M_TRIM_THRESHOLD, -1);
 constexpr std::uintptr_t H= std::uintptr_t(1) << 21;
 // 番地の上限で断られたら、半分にして取り直す。
 for (int pad= 1 << 30; pad >= 1 << 26; pad>>= 1) {
  mallopt(M_TOP_PAD, pad);
  if (void* p= std::malloc(1 << 18)) {  // 今の空きより大きく頼んで、ヒープを伸ばさせる
   const std::uintptr_t a= (reinterpret_cast<std::uintptr_t>(p) + H - 1) & ~(H - 1), b= reinterpret_cast<std::uintptr_t>(sbrk(0)) & ~(H - 1);
   if (a < b) madvise(reinterpret_cast<void*>(a), b - a, MADV_HUGEPAGE);
   std::free(p);
   break;
  }
 }
 mallopt(M_TOP_PAD, 1 << 26);
 return true;
}
inline const bool ready= init();
}  // namespace huge_heap_internal
#endif
