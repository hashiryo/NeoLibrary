#pragma once
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <new>
#include <utility>
#include <vector>
#ifdef __linux__
#include <sys/mman.h>
#endif
namespace alloc_internal {
// 以下、生の領域と huge page を頼む vector の allocator。境目 (THRESH) は huge page を頼む大きさで、口のテンプレート引数にする。
// 丸めは境目から決める。境目が 2 MB 未満なら長さを 2 MB の倍数にし (2 MB の huge page を 1 枚以上載せるため)、2 MB なら
// 4 KB の倍数にする。StaggerAlloc だけは、ずらした先頭を 2 MB 境界に切り下げて返すので、境目によらず長さを 2 MB の倍数にする。
// 0 で埋める領域 (ZERO) は Linux では mmap の 0 のページに頼り、2 MB 未満と mmap に失敗したときは calloc にする。
// 0 で埋めない領域は Linux では mmap に置き、2 MB 未満と mmap に失敗したときは new T[n] にする。
constexpr std::size_t HPAGE= std::size_t(1) << 21, PG= 4096;
template <std::size_t THRESH> constexpr std::size_t raw_round= THRESH < HPAGE ? HPAGE : PG;
#ifdef __linux__
// 2 MB 余分に mmap して 2 MB 境界に揃え、前後を munmap で切り、huge page を頼む。失敗したら nullptr を返す。
[[gnu::always_inline]] inline void* mmap_hpage(std::size_t len) {
 void* m= mmap(nullptr, len + HPAGE, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
 if(m == MAP_FAILED) return nullptr;
 char *q= static_cast<char*>(m), *a= reinterpret_cast<char*>((reinterpret_cast<std::uintptr_t>(q) + HPAGE - 1) & ~(HPAGE - 1));
 if(a != q) munmap(q, a - q);
 munmap(a + len, q + HPAGE - a);
 madvise(a, len, MADV_HUGEPAGE);
 return a;
}
#endif
// 1 本の mmap を切り分けて使う、T の n 個分の生の領域。先頭は 2 MB 境界に揃える。
template <class T= unsigned, bool ZERO= false, bool POPULATE= false, std::size_t THRESH= HPAGE>
class RawRegion {
public:
 T* p= nullptr;
#ifdef __linux__
 std::size_t mapped= 0;  // mmap で取った大きさ
#endif
private:
 void release() {
#ifdef __linux__
  if(mapped) {
   munmap(p, mapped);
   return;
  }
#endif
  if constexpr(ZERO) std::free(p);
  else delete[] p;
 }
public:
 RawRegion()= default;
 explicit RawRegion(std::size_t n) { allocate(n); }
 void allocate(std::size_t n) {
  const std::size_t bytes= n * sizeof(T);
#ifdef __linux__
  if(bytes >= THRESH) {
   constexpr std::size_t R= raw_round<THRESH>;
   const std::size_t b= (bytes + R - 1) & ~(R - 1);
   if(void* a= mmap_hpage(b)) {
    if constexpr(POPULATE) madvise(a, b, 23);  // MADV_POPULATE_WRITE (Linux 5.14 から。古い kernel では何もしない)
    p= reinterpret_cast<T*>(a), mapped= b;
    return;
   }
  }
#endif
  if constexpr(ZERO) p= static_cast<T*>(std::calloc(bytes ? bytes : 1, 1));
  else p= new T[n];
 }
 ~RawRegion() { release(); }
 RawRegion(const RawRegion&)= delete;
 RawRegion& operator=(const RawRegion&)= delete;
 RawRegion(RawRegion&& o) noexcept: p(o.p) {
#ifdef __linux__
  mapped= o.mapped, o.mapped= 0;
#endif
  o.p= nullptr;
 }
 RawRegion& operator=(RawRegion&& o) noexcept {
  if(this != &o) {
   release();
   p= o.p, o.p= nullptr;
#ifdef __linux__
   mapped= o.mapped, o.mapped= 0;
#endif
  }
  return *this;
 }
 T* get() const { return p; }
};
// 2 MB 以上の確保を、Linux では 2 MB 境界の mmap に置いて MADV_HUGEPAGE を頼む vector の allocator。境目と丸めは RawRegion と同じで、
// 2 MB 未満と Linux 以外は std::allocator<T> に任せる (alignas 付きの型は型の揃えになる)。
template <class T, std::size_t THRESH= HPAGE> struct MmapAlloc {
 using value_type= T;
 template <class U> struct rebind {
  using other= MmapAlloc<U, THRESH>;
 };
 MmapAlloc()= default;
 template <class U> MmapAlloc(const MmapAlloc<U, THRESH>&) {}
 T* allocate(std::size_t n) {
#ifdef __linux__
  if(n * sizeof(T) >= THRESH) {
   constexpr std::size_t R= raw_round<THRESH>;
   const std::size_t bytes= (n * sizeof(T) + R - 1) & ~(R - 1);
   void* a= mmap_hpage(bytes);
   if(!a) throw std::bad_alloc();
   return reinterpret_cast<T*>(a);
  }
#endif
  return std::allocator<T>().allocate(n);
 }
 void deallocate(T* p, std::size_t n) {
#ifdef __linux__
  if(n * sizeof(T) >= THRESH) {
   constexpr std::size_t R= raw_round<THRESH>;
   munmap(p, (n * sizeof(T) + R - 1) & ~(R - 1));
   return;
  }
#endif
  std::allocator<T>().deallocate(p, n);
 }
 template <class U> bool operator==(const MmapAlloc<U, THRESH>&) const { return true; }
 template <class U> bool operator!=(const MmapAlloc<U, THRESH>&) const { return false; }
};
// resize で新しい要素を 0 で埋めない MmapAlloc (どの要素も使う前に必ず書く配列用)。
template <class T, std::size_t THRESH= HPAGE> struct MmapAllocNoInit: MmapAlloc<T, THRESH> {
 using value_type= T;
 template <class U> struct rebind {
  using other= MmapAllocNoInit<U, THRESH>;
 };
 MmapAllocNoInit()= default;
 template <class U> MmapAllocNoInit(const MmapAllocNoInit<U, THRESH>&) {}
 template <class U> void construct(U* p) noexcept { ::new(static_cast<void*>(p)) U; }
 template <class U, class... A> void construct(U* p, A&&... a) { ::new(static_cast<void*>(p)) U(std::forward<A>(a)...); }
 template <class U> bool operator==(const MmapAllocNoInit<U, THRESH>&) const { return true; }
};
// 確保ごとに先頭をずらす vector の allocator。Tag ごとに数え方を分け、k 回目は (k mod 16) * (2048 + 64) byte ずらす。
// 同じ添字で引く配列がどれも 2 MB 境界から始まると、同じ添字の要素がキャッシュの同じ組を取り合うので、ずらす。
// ずらした分は 2 MB 未満なので、返すときは 2 MB 境界へ切り下げて先頭に戻す。
template <class Tag> inline unsigned stagger_count= 0;
template <class T, class Tag= void> struct StaggerAlloc {
 using value_type= T;
 static constexpr std::size_t STEP= 2048 + 64;
 template <class U> struct rebind {
  using other= StaggerAlloc<U, Tag>;
 };
 StaggerAlloc()= default;
 template <class U> StaggerAlloc(const StaggerAlloc<U, Tag>&) {}
 T* allocate(std::size_t n) {
#ifdef __linux__
  if(n * sizeof(T) >= HPAGE) {
   const std::size_t off= (stagger_count<Tag>++ % 16) * STEP, len= (n * sizeof(T) + off + HPAGE - 1) & ~(HPAGE - 1);
   void* a= mmap_hpage(len);
   if(!a) throw std::bad_alloc();
   return reinterpret_cast<T*>(static_cast<char*>(a) + off);
  }
#endif
  return static_cast<T*>(::operator new(n * sizeof(T)));
 }
 void deallocate(T* p, [[maybe_unused]] std::size_t n) {
#ifdef __linux__
  if(n * sizeof(T) >= HPAGE) {
   char* a= reinterpret_cast<char*>(reinterpret_cast<std::uintptr_t>(p) & ~std::uintptr_t(HPAGE - 1));
   munmap(a, (n * sizeof(T) + (reinterpret_cast<char*>(p) - a) + HPAGE - 1) & ~(HPAGE - 1));
   return;
  }
#endif
  ::operator delete(p);
 }
 template <class U> bool operator==(const StaggerAlloc<U, Tag>&) const { return true; }
 template <class U> bool operator!=(const StaggerAlloc<U, Tag>&) const { return false; }
};
// resize で新しい要素を 0 で埋めない StaggerAlloc (待ち行列や印の配列用)。
template <class T, class Tag= void> struct StaggerAllocNoInit: StaggerAlloc<T, Tag> {
 using value_type= T;
 template <class U> struct rebind {
  using other= StaggerAllocNoInit<U, Tag>;
 };
 StaggerAllocNoInit()= default;
 template <class U> StaggerAllocNoInit(const StaggerAllocNoInit<U, Tag>&) {}
 template <class U> void construct(U* p) noexcept { ::new(static_cast<void*>(p)) U; }
 template <class U, class... A> void construct(U* p, A&&... a) { ::new(static_cast<void*>(p)) U(std::forward<A>(a)...); }
 template <class U> bool operator==(const StaggerAllocNoInit<U, Tag>&) const { return true; }
};
// 0 で埋まった bytes byte の領域を取る。2 MB 以上なら Linux では 2 MB 境界の mmap に置いて MADV_HUGEPAGE を頼み、mapped を true にする。
inline void* alloc_zero(std::size_t bytes, bool& mapped) {
 mapped= false;
#ifdef __linux__
 if(bytes >= HPAGE) {
  if(void* a= mmap_hpage(bytes)) {
   mapped= true;
   return a;
  }
 }
#endif
 return std::calloc(bytes, 1);
}
inline void free_zero(void* p, [[maybe_unused]] std::size_t bytes, [[maybe_unused]] bool mapped) {
#ifdef __linux__
 if(mapped) {
  munmap(p, bytes);
  return;
 }
#endif
 std::free(p);
}
#ifdef __linux__
// [p, p + bytes) の内側にある 2 MB の区切りに huge page を頼み、ページの区切りをまとめて用意させる。
[[gnu::always_inline]] inline void madvise_huge_populate(void* p, std::size_t bytes) {
 const std::uintptr_t s= reinterpret_cast<std::uintptr_t>(p), e= s + bytes;
 const std::uintptr_t hs= (s + HPAGE - 1) & ~(HPAGE - 1), he= e & ~(HPAGE - 1);
 if(hs < he) madvise(reinterpret_cast<void*>(hs), he - hs, MADV_HUGEPAGE);
 const std::uintptr_t ps= (s + PG - 1) & ~(PG - 1), pe= e & ~(PG - 1);
 if(ps < pe) madvise(reinterpret_cast<void*>(ps), pe - ps, 23);  // MADV_POPULATE_WRITE
}
#endif
// v に n 個分の領域を取り (中身はまだ書かない)、Linux ではその領域のページに huge page を頼む。vector の領域は 2 MB 境界から始まるとは
// 限らないので、huge page に載るのは領域の内側にある 2 MB の区切りだけになる。
template <class T> inline void reserve_huge(std::vector<T>& v, std::size_t n) {
 v.reserve(n);
#ifdef __linux__
 const std::uintptr_t b= reinterpret_cast<std::uintptr_t>(v.data()) & ~std::uintptr_t(4095), e= (reinterpret_cast<std::uintptr_t>(v.data() + n) + 4095) & ~std::uintptr_t(4095);
 if(b < e) madvise(reinterpret_cast<void*>(b), e - b, MADV_HUGEPAGE);
#endif
}
// 長さ n の返す列。2^19 byte 以上なら、確保だけしてから 2 MB 境界に揃った中の部分に huge page を頼み、ページの境界に揃った中の部分を
// まとめて用意させてから 0 で埋める (返す vector は std::allocator で確保するしかないので、この順にする)。
template <class T> std::vector<T> make_huge_vector(std::size_t n) {
 std::vector<T> v;
#ifdef __linux__
 if(n * sizeof(T) >= (std::size_t(1) << 19)) {
  v.reserve(n);
  madvise_huge_populate(v.data(), n * sizeof(T));
 }
#endif
 v.resize(n);
 return v;
}
// 容量 n、長さ 0 の返す列 (n 個まで push_back で詰める用)。2^19 byte 以上なら、確保だけしてから 2 MB 境界に揃った中の部分に
// huge page を頼み、ページの境界に揃った中の部分をまとめて用意させる。
template <class T> std::vector<T> make_huge_reserved(std::size_t n) {
 std::vector<T> v;
 v.reserve(n);
#ifdef __linux__
 if(n * sizeof(T) >= (std::size_t(1) << 19)) madvise_huge_populate(v.data(), n * sizeof(T));
#endif
 return v;
}
}  // namespace alloc_internal
