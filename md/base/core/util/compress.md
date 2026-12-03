---
title: 座標圧縮
documentation_of: ../../neo/base/core/util/compress.hpp
---

整数の列 `a` の各要素を、その要素より小さい値の種類数 (順位) に置き換えます。返り値は重複を除いて昇順に並べた値の列 `xs` で、`xs[a[i]]` が元の `a[i]` になります。

```cpp
template <class T> std::vector<T> compress(std::vector<T>& a);
```

`T` は整数の型です。4 byte と 8 byte の整数は下の道で求め、ほかの大きさの整数は、写しを並べて重複を除いてから各要素を二分探索で引きます。

値と添字を値の上の桁で振り分け、塊の中を u32 の鍵の AVX2 のソーティングネットワークで並べて、並べたその場で順位を数えて `a` に書きます。塊は値の順に並んでいて、違う塊の値は必ず違うので、順位は塊をまたいで数え続ければよく、並べた列を書いてから読み直す手間が要りません。4 byte の値は値と添字を 64 bit に詰め、8 byte の値は値と添字を別の配列に振り分けます。桁は、要素によって違う bit の幅と、最大値と最小値の差の幅の狭い方から選びます (差の方なら、最小値を引いた鍵の上の桁)。符号付きの値が 0 をまたぐと、最上位 bit を反転した鍵の違う bit は 32 bit 全部に広がりますが、差の幅は狭いことがあるためです。値の種類が 1024 個以下ならハッシュ表で順位を引き、桁より下の bit が全要素で同じなら振り分けずに塊の番号から順位を引きます。

procon-judge の self-sort-compress-u32 (一様な u32 を $10^6$ 個) では、EPYC 9V45 の x64-gcc で最大 6.3 ms ほどでした。Library の compress と同じ手順 (写しを `std::sort` と `std::unique` で並べ、各要素を `std::lower_bound` で引く) の 179 ms に対して 29 倍です。i64 の self-sort-compress-i64 では、同じ CPU で 13.7 ms ほど (同じ手順の 14 倍) でした。競プロでよく出る長さは self-sort-compress-mid-u32 で測っています。長さ $10^4$ から $5 \times 10^5$ の配列を数本ずつ、合わせて $10^6$ 個ほどで、EPYC 9V74 の x64-gcc で最大 9.5 ms ほどでした。要素によって違う bit だけを桁に分けた LSD (8.1 ms) と 2 割の内で、値の種類が少ない列ではこの関数の方が 3 倍ほど速く出ます。Intel の Xeon では、u32 で 16〜20 ms ほど (6973P-C と 8370C)、i64 で 33〜40 ms ほど (8573C、6973P-C、8370C) です。u32 では、どの CPU でも、写し元の提出 (pack_msd16_net32_fused_all) より 2〜7 % 遅く出ています。理由はまだ見ていません。

## 並べ替えて重複を除くだけなら `sort_unique`

値の列を昇順に並べて重複を除くだけなら、`compress` ではなく `sort_unique` を使います。`compress` は各要素を順位に置き換えるので、値から順位への対応が要るときに使います。`sort_unique` は `std::sort` と `std::unique` と `erase` をその場で書いたのと同じで、どの型も `std::sort` で並べます。`compress` の核は AVX2 のネットワークなので、小さい列や 64 bit の型では `std::sort` より重いことがあります。

```cpp
template <class It> It sort_unique(It first, It last);
template <class T> void sort_unique(std::vector<T>& a);
template <class T, class Cmp> void sort_unique(std::vector<T>& a, Cmp cmp);
```

- `[first, last)` の版は、並べて重複を除いた終わりを返します。列は縮めないので、`std::unique` と同じく、残すべきでない要素は前に詰めるだけです。前後を区切った区間を並べるときはこちらを使います。
- 列の版は、その場で `erase` して縮めます。
- `cmp` の版は、`cmp` で並べ、`cmp` の同値 (どちらも小さくない) どうしを同じとみなして除きます。並べ方と重複の判定が同じ関係でないとき (EPS で近い点を同じとみなすときなど) は使わず、`std::sort` と `std::unique` をその場で書きます。
