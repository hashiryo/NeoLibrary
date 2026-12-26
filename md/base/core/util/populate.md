---
title: ページを先に用意させる核と huge page の頼み方 (確保の共通の部品)
documentation_of: ../../neo/base/core/util/populate.hpp
---

確保した領域のページを、触る前に `MADV_POPULATE_WRITE` でまとめて用意させる核です。公開の名前ではありません。

```cpp
namespace populate_internal {
inline void populate(const void* p, std::size_t bytes);
inline void advise_huge(const void* p, std::size_t bytes);
}
```

`[p, p + bytes)` にかかるページのうち、4 KiB の境で丸めた内側だけに `madvise(..., MADV_POPULATE_WRITE)` をかけます。1 ページずつ page fault を起こさずに済みます。Linux 5.14 より前の kernel では効果がなく、Linux 以外では何もしません。

[gf2p64_kernel](../convolve/gf2p64_kernel.md) と [prime_pi](../../../algo/count/nt/prime_pi.md) の 2 本が、内部の名前空間から `using populate_internal::populate;` で使います。2 本に同じ本文の関数があったので、ここにまとめました。gf2p64_kernel にあった名前は `advise` でしたが、`populate` にそろえました。

`advise_huge` は、`[p, p + bytes)` の中の 2 MB 境界で区切った分に huge page を頼みます。`std::vector` の領域のように 2 MB 境界から始まらないものに、`reserve` のあと、触る前に使います。[CumSumQuotient](../nt/quotient.md) の表が使っています。
