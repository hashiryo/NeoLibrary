---
title: 列の並べ替えと重複の除去 (sort_unique)
documentation_of: ../../neo/base/core/util/sort_unique.hpp
---

列を昇順に並べ、重複を除きます。値の列を並べて重複を除くだけなら、[compress](compress.md) ではなくこちらを使います。`compress` は各要素を順位に置き換えるので値から順位への対応が要るときに使い、核が AVX2 のネットワークなので小さい列や 64 bit の型では `std::sort` より重いことがあります。`sort_unique` はどの型も `std::sort` で並べ、`std::sort` と `std::unique` と `erase` をその場で書いたのと同じで、展開されれば機械語も変わりません。

```cpp
template <class It> It sort_unique(It first, It last);
template <class T> void sort_unique(std::vector<T>& a);
template <class T, class Cmp> void sort_unique(std::vector<T>& a, Cmp cmp);
```

- `[first, last)` の版は、並べて重複を除いた終わりを返します。列は縮めないので、`std::unique` と同じく、残すべきでない要素は前に詰めるだけです。前後を区切った区間を並べるときはこちらを使います。
- 列の版は、その場で `erase` して縮めます。
- `cmp` の版は、`cmp` で並べ、`cmp` の同値 (どちらも小さくない) どうしを同じとみなして除きます。並べ方と重複の判定が同じ関係でないとき (EPS で近い点を同じとみなすときなど) は使わず、`std::sort` と `std::unique` をその場で書きます。

[compress](compress.md) のヘッダはこのヘッダを include しているので、`compress` を使う提出は今までどおり `compress.hpp` を include すれば `sort_unique` も使えます。`sort_unique` だけを使うヘッダはこのヘッダを include し、`compress.hpp` が読む `simd.hpp` (AVX2 の入口) を読まずに済ませます。
