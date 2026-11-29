---
title: huge page の確保
documentation_of: ../../neo/base/core/util/alloc.hpp
---

`std::vector` の確保を `operator new` に差し替え、1 MB 以上の配列を 2 MB 境界に寄せて Linux では huge page を頼むアロケータです。1 MB 未満の確保は 64 byte 境界に寄せます。

```cpp
namespace alloc_internal {
template <class T, std::size_t OFF = 0> struct Alloc;        // 値を 0 で埋める
template <class T, std::size_t OFF = 0> struct AllocNoInit;   // resize で値を 0 で埋めない
}
std::vector<int, alloc_internal::Alloc<int>> a(n);
```

`Alloc<T, OFF>` は、確保の大きさに `OFF` byte を足してから 64 byte か 2 MB に寄せ、返す先頭を `OFF` byte ずらします。同じ添字で引く 2 本の配列を同じ 2 MB 境界から始めないために使います (セグメント木の遅延と印)。

`AllocNoInit<T, OFF>` は `Alloc<T, OFF>` の `construct` を、値を 0 で埋めない形に差し替えたものです。どの要素も使う前に必ず書く配列 (表を組む段で全部書くなど) に使います。
