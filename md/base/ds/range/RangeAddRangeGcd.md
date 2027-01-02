---
title: 区間加算と区間の最大公約数
documentation_of: ../../neo/base/ds/range/RangeAddRangeGcd.hpp
---

整数の列について、半開区間 `[l, r)` の各値に `delta` を足すことと、区間の最大公約数を求めることができます。

```cpp
template <std::signed_integral T = std::int64_t>
class RangeAddRangeGcd {
 public:
  RangeAddRangeGcd();
  explicit RangeAddRangeGcd(std::span<const T> values);
  int size() const;                                  // O(1)
  T get(int index);                                  // O(log n)
  void add(int first, int last, T delta);            // [first, last) に delta を足す。O(log n log M)
  std::make_unsigned_t<T> gcd(int first, int last);  // [first, last) の最大公約数。空区間は 0。O(log n log M)
};
```

`T` は符号付き整数型です。$M$ を値の絶対値の上限とし、最大公約数 1 回を $O(\log M)$ と数えて、構築は $O(n \log M)$ です。加算のあとの値が `T` に収まるようにしてください。`NDEBUG` でないときは、範囲外の添字と区間が例外 (`std::out_of_range`) で止まります。

階差の列 `d_i = a_i - a_{i-1}` を持ちます。区間 `[l, r)` への加算は `d_l` に `delta` を足し、`r < n` なら `d_r` から `delta` を引くだけで済みます。区間の最大公約数は $\gcd(a_l, |d_{l+1}|, \ldots, |d_{r-1}|)$ なので、`a_l` は階差の和の木 (Fenwick 木)、差の絶対値の区間の最大公約数はセグメント木で求めます。どちらも最大公約数を $O(\log n)$ 回計算します。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Range_Add_Range_Gcd.cpp` (CC0-1.0) の写しです。本体は名前空間 `range_add_range_gcd_internal` に閉じ、外には `RangeAddRangeGcd` だけを `using` で出しました。同梱の Fenwick 木は公開の `Fenwick` (和のモノイド `monoid::Sum`、型は `T` の符号なし型) に、同梱のセグメント木は公開の `SegmentTree` に [monoid::Gcd](../../core/algebra/monoid/Gcd.md) を渡したものに替えました。入力の検査は `NDEBUG` のときに省きます。

AtCoder ARC017 D の提出 (`lib-neo.cpp`) の 22 ケースの最大は、x64-gcc で 28 ms、x64-clang で 22 ms、arm-gcc で 37 ms、arm-clang で 35 ms でした (procon-judge の run 52900038787)。
