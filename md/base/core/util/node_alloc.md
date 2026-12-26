---
title: 節を 1 個ずつ確保する容器の allocator
documentation_of: ../../neo/base/core/util/node_alloc.hpp
---

`std::map`、`std::set`、`std::list` のように、節を 1 個ずつ確保しては解放する容器に渡す allocator です。

```cpp
template <class T> class NodeAlloc;

std::map<int, int, std::less<int>, NodeAlloc<std::pair<const int, int>>> mp;
std::set<int, std::less<int>, NodeAlloc<int>> st;
```

節は、同じ型の容器の全部で共有する領域から取ります。解放した節は、次の確保で使い回します。`malloc` を 1 回ずつ呼ぶより速く、`std::pmr` のプールと違って状態を持たないので、容器をたくさん作っても重くならず、写しも入れ替えも普通の容器と同じにできます。

2 つ注意があります。使った節の領域は、プログラムが終わるまで OS に返しません。いくつものスレッドから同時に使うことはできません。

## 中身

節の領域は、32 個から始めて、足りなくなるたびに 2 倍の個数 (最大 $2^{14}$ 個) をまとめて確保します。解放した節は、節の領域そのものに次の節の番地を書いて、1 本の列につなぎます。確保はこの列の先頭を取るだけです。使われている節が 1 つも無くなったら、最初の領域の先頭から詰め直します。テストケースごとに容器を作り直しても、続けて作った節が離れた番地に散らばりません。2 個以上をまとめて確保するとき (`std::vector` などに渡したとき) は、`std::allocator` に任せます。
