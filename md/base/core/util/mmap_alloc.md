---
title: mmap の生の領域と vector の allocator
documentation_of: ../../neo/base/core/util/mmap_alloc.hpp
---

`mmap` を 1 本取って切り分けて使う生の領域と、`mmap` に置く vector の allocator です。

```cpp
namespace alloc_internal {
template <class T = unsigned, bool ZERO = false, bool POPULATE = false, std::size_t THRESH = std::size_t(1) << 21> class RawRegion;
template <class T, std::size_t THRESH = std::size_t(1) << 21> struct MmapAlloc;         // 値を 0 で埋める
template <class T, std::size_t THRESH = std::size_t(1) << 21> struct MmapAllocNoInit;   // resize で値を 0 で埋めない
template <class T, class Tag = void> struct StaggerAlloc;                               // 確保ごとに先頭をずらす
template <class T, class Tag = void> struct StaggerAllocNoInit;
void* alloc_zero(std::size_t bytes, bool& mapped);
void free_zero(void* p, std::size_t bytes, bool mapped);
template <class T> void reserve_huge(std::vector<T>& v, std::size_t n);
template <class T> std::vector<T> make_huge_vector(std::size_t n);     // 長さ n の列
template <class T> std::vector<T> make_huge_reserved(std::size_t n);   // 容量 n、長さ 0 の列
}
```

境目 `THRESH` は huge page を頼む大きさで、口のテンプレート引数です。丸めは境目から決めます。境目が 2 MB 未満なら長さを 2 MB の倍数にし (2 MB の huge page を 1 枚以上載せるため)、2 MB なら 4 KB の倍数にします。`StaggerAlloc` だけは、ずらした先頭を 2 MB 境界に切り下げて返すので、境目によらず長さを 2 MB の倍数にします。

`RawRegion<T, ZERO, POPULATE, THRESH>` は `T` の `n` 個分の生の領域で、`T* get()` と公開のメンバ `p` で先頭を返します。`ZERO` なら mmap の 0 のページに頼って 0 で埋め、2 MB 未満と mmap に失敗したときは `calloc` にします。`POPULATE` なら `MADV_HUGEPAGE` のあとに `MADV_POPULATE_WRITE` (23) でページを用意させます。`Matrix` の作業領域と `sort`、`argsort`、`compress` の作業配列は、`2^19` を渡して小さな配列も huge page 側に寄せます。`linalg_internal::Region` は `RawRegion<unsigned, false, true, std::size_t(1) << 19>` の別名です。

`MmapAlloc<T, THRESH>` は、`RawRegion` と同じ置き方の vector の allocator で、境目未満と Linux 以外は `std::allocator<T>` に任せます。`Matrix` の値の配列 (`linalg_internal::hvec`) は `THRESH = 2^19` です。

`StaggerAlloc<T, Tag>` は、2 MB 以上の確保の先頭を確保ごとにずらす vector の allocator です。`Tag` ごとに数え、k 回目は (k mod 16) × (2048 + 64) byte ずらします。同じ添字で引く配列がどれも 2 MB 境界から始まると、同じ添字の要素がキャッシュの同じ組を取り合うためです。ずらした分は 2 MB 未満なので、返すときは 2 MB 境界へ切り下げて先頭に戻します。

`alloc_zero` と `free_zero` は、0 で埋まった領域と解放の対です。`HashMap` の表のように、ポインタと `mapped` を持つ側が呼びます。

`reserve_huge(v, n)` は `v` を `n` 個分だけ確保し、領域の内側にある 2 MB の区切りに huge page を頼みます。`make_huge_vector(n)` は長さ `n` の列を、`make_huge_reserved(n)` は容量 `n`、長さ 0 の列 (n 個まで `push_back` で詰める用) を、2 MB の区切りへの huge page とページの用意をしてから返します。

`Alloc`、`AllocNoInit`、`AllocPopulate` の 3 つは [alloc](alloc.md) にあります。
