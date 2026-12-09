---
title: 区間の相異なる値の数
documentation_of: ../../neo/base/ds/range/RangeCountDistinct.hpp
---

静的な列について、区間 `[l, r)` の相異なる値の数を答えます。列は作ったあと変えられません。

```cpp
class RangeCountDistinct;
template <class T> explicit RangeCountDistinct(const std::vector<T>& a);
std::size_t query(int l, int r) const;  // a[l, r) の相異なる値の数。0 <= l <= r <= N
```

`T` は整数の型です。整数でない型も、`<` で比べられれば渡せます。区間は $0 \le l \le r \le N$ で使います。空の区間を渡すと 0 を返します。計算量は、構築が $O(N \log N)$、1 回の `query` が $O(\log N)$ です。

```cpp
std::vector<int> a = {5, 1, 5, 2};
RangeCountDistinct d(a);
d.query(0, 2);  // 2 (5, 1)
d.query(0, 3);  // 2 (5, 1, 5)
d.query(1, 4);  // 3 (1, 5, 2)
```

## 中身

作るときに、各位置 i について、同じ値が前に出た位置 + 1 (無ければ 0) の列を作ります。`[l, r)` の相異なる値の数は、この列の `[l, r)` のうち l + 1 未満のものの数に等しくなります。値ごとに、区間で最初に出る位置だけが l + 1 未満になるためです。この列の値は 0 以上 N 以下なので、詰め直さずにそのまま順位として使う [WaveletMatrix](WaveletMatrix.md)`<int, false>` に載せ、`count_lt` で数えます。

前の位置は、整数の型の値なら `compress` (neo/base/core/util/compress.hpp) で順位に詰めてから、順位ごとの最後の位置の配列で引きます。ほかの型は、値の順に添字を並べて順位を振ります。

procon-judge の yosupo-static-range-count-distinct ($N, Q \le 5 \times 10^5$) で、この形は同じ束の x64-gcc (EPYC 9V45) で 52.7 ms でした。同じ束の 4 分の wavelet matrix に載せた形 (wm4) は 65.4 ms、8 分の形 (wm8) は 53.6 ms です。今の Library の `RangeCountDistinct` (`std::map` で前の位置を引く) は、別の回の Intel Xeon で 486.5 ms でした。記録は algo-notes の notes/wavelet-matrix.md にあります。
