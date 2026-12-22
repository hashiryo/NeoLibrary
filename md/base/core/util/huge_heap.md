---
title: malloc のヒープを huge page に載せる
documentation_of: ../../neo/base/core/util/huge_heap.hpp
---

include するだけで、glibc の malloc のヒープを、OS に返さず huge page に載せる設定に変えます。関数や型はありません。glibc 以外 (macOS、Windows の Codeforces など) では何もしません。

```cpp
#include "neo/base/core/util/huge_heap.hpp"  // ほかの include より前に置く
```

確保が多いプログラムや、2 MB を超える配列をばらばらの番地で読むプログラムで速くなります。触ったページは 2 MB 単位で数えられるのでメモリの使用量が増え、メモリの制限が小さい問題では使いません。既定では効かせず、使うかどうかは提出ごとに選びます。

## 中身

ふつうの glibc は、128 KB 以上の確保を `mmap` で取って `free` で OS に返し、ヒープの端が空いたときも OS に返します。取り直すたびに、4 KB のページの割り当てと 0 埋めがかかります。

- `mallopt(M_MMAP_MAX, 0)` で `mmap` を使わせず、`mallopt(M_TRIM_THRESHOLD, -1)` でヒープの端を返させません。一度触ったページを使い回します。
- `M_TOP_PAD` を 1 GB にして小さい確保を 1 回し、ヒープの先を番地だけ伸ばします (触るまでメモリは使いません)。番地の上限で断られたら、64 MB まで半分ずつ減らして取り直します。
- 伸ばした範囲の 2 MB の境界から先に `madvise(MADV_HUGEPAGE)` を掛けます。Linux の透過的な huge page の設定が `madvise` (AtCoder や procon-judge の CI と同じ) でも効きます。
- 設定は、このヘッダの inline 変数の初期化で、`main` より前に 1 回だけ行います。

[alloc.hpp](alloc.md) のアロケータは配列ごとに huge page を頼むもので、このヘッダはヒープ全体に効きます。併用してもかまいません。

## 測った値

procon-judge で、動的な確保の多い 20 問を、そのままの提出とこの設定の提出で同じ回に測りました (run 50984583754、x64 の gcc と clang の 40 組)。合計時間の比の幾何平均は 0.897 で、最もよかったのは segment-add-get-min の 0.66、最も悪かったのは incremental-msf の 1.07 でした。メモリの最大は segment-add-get-min で 311 MB から 564 MB に増えました。

返さない設定だけ (`mmap` を使わせず、端を返させない) では、比の幾何平均は 0.986 でした。効いているのは huge page の方です。
