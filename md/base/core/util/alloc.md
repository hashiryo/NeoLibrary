---
title: huge page の確保
documentation_of: ../../neo/base/core/util/alloc.hpp
---

`std::vector` の確保を `operator new` に差し替え、1 MB 以上の配列を 2 MB 境界に寄せて Linux では huge page を頼むアロケータです。1 MB 未満の確保は 64 byte 境界に寄せます。

```cpp
namespace alloc_internal {
template <class T, std::size_t OFF = 0> struct Alloc;           // 値を 0 で埋める
template <class T, std::size_t OFF = 0> struct AllocNoInit;     // resize で値を 0 で埋めない
template <class T, std::size_t OFF = 0> struct AllocPopulate;   // 上に加えて、Linux では触る前にページを用意させる
}
std::vector<int, alloc_internal::Alloc<int>> a(n);
```

`Alloc<T, OFF>` は、確保の大きさに `OFF` byte を足してから 64 byte か 2 MB に寄せ、返す先頭を `OFF` byte ずらします。同じ添字で引く 2 本の配列を同じ 2 MB 境界から始めないために使います (セグメント木の遅延と印)。

`AllocNoInit<T, OFF>` は `Alloc<T, OFF>` の `construct` を、値を 0 で埋めない形に差し替えたものです。どの要素も使う前に必ず書く配列 (表を組む段で全部書くなど) に使います。

`ZMod` のように既定の構築が 0 を入れる型は、`no_init` という型の別名を持たせておくと、`AllocNoInit` が構築を省きます。無いと、`resize` のたびに全体へ 0 を書きます。長さ $2^{17}$ の合成では作業の配列が 40 MB ほどあり、この 0 埋めが、L2 から外れる書き込みの 4 分の 1 を占めていました。

`AllocPopulate<T, OFF>` は `AllocNoInit<T, OFF>` に、1 MB 以上の確保で Linux の `MADV_HUGEPAGE` のあとに `MADV_POPULATE_WRITE` (23) を呼ぶ道を足したものです。触らない枠が残る配列 (頂点ごとの枠のうち使わない所が残る記録など) を、計測の前にページへ用意させたいときに使います。触った所だけでは、残った枠の 2 MB のまとまりを huge page に畳めないためです。用意させる分だけ構築の時間とメモリが増えるので、穴の無い配列や、構築の重さが問題になる所には使いません。

`mmap` を 1 本取って切り分けて使う生の領域と、`mmap` に置く vector の allocator は [mmap_alloc](mmap_alloc.md) にあります。
